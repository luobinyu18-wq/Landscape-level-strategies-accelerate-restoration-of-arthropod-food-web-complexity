




from pathlib import Path
import json
import math
import numpy as np
import pandas as pd

def ndtr(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))

ROOT = Path(__file__).resolve().parents[1]
(ROOT/'results').mkdir(parents=True, exist_ok=True)
raw = pd.read_csv(ROOT/'inputs/plot_guild_inputs.csv')
d = raw.loc[raw.role.eq('consumer')].copy()
diet = ['P', 'L', 'S', 'B', 'F', 'Fa']
spatial = ['above', 'epi', 'hemi', 'eu']
defence = ['Carnivore', 'Agility', 'PhysicalProtection', 'Metabolites']
trait_cols = diet + spatial + defence + ['PPMRopt', 'PPMRwidth']
meta = d.groupby('Group')[['BroadCategory', 'MetabolicType']].agg(lambda x: x.mode().iat[0])
traits = d.groupby('Group')[trait_cols].median()
names = sorted(traits.index)
traits = traits.loc[names]
meta = meta.loc[names]

predators = traits['Fa'].gt(0)
parasitoids = set(['Hymenoptera_Parasitoid', 'Bombyliidae', 'Tachinidae'])
constraints = [(meta.loc[n,'BroadCategory'], meta.loc[n,'MetabolicType'],
                bool(predators.loc[n]), n in parasitoids) for n in names]
ranges = traits.max() - traits.min()
ranges.loc[ranges.eq(0)] = 1
scaled = (traits - traits.min()) / ranges

blocks = [diet, spatial, defence, ['PPMRopt', 'PPMRwidth']]
dist = sum(np.abs(scaled[cols].to_numpy()[:, None, :] - scaled[cols].to_numpy()[None, :, :]).mean(axis=2) for cols in blocks)/len(blocks)
clusters = [[i] for i in range(len(names))]
merges = []
while len(clusters) > 15:
    candidates = []
    for i in range(len(clusters)):
        for j in range(i+1, len(clusters)):
            if constraints[clusters[i][0]] == constraints[clusters[j][0]] and len(clusters[i])+len(clusters[j]) <= 3:
                score = float(dist[np.ix_(clusters[i],clusters[j])].max())
                candidates.append((score, tuple(names[k] for k in clusters[i]), tuple(names[k] for k in clusters[j]), i,j))
    if not candidates:
        raise ValueError('Ecological constraints prevent coarsening to 15 groups.')
    score, left, right, i,j = min(candidates)
    merges.append({'left': list(left), 'right': list(right), 'distance': score})
    combined = sorted(clusters[i] + clusters[j])
    clusters = [c for k,c in enumerate(clusters) if k not in (i,j)] + [combined]
    clusters.sort(key=lambda c: tuple(names[k] for k in c))

mapping = {}
map_rows = []
for index, members in enumerate(clusters, 1):
    gid = f'C{index:02d}'
    label = ' + '.join(names[k] for k in members)
    for k in members:
        mapping[names[k]] = gid
        map_rows.append({'original_group': names[k], 'coarse_group': gid,
                         'coarse_members': label,
                         'compartment': meta.loc[names[k],'BroadCategory'],
                         'metabolic_type': meta.loc[names[k],'MetabolicType'],
                         'fine_small': names[k]+'__small', 'fine_large': names[k]+'__large'})
pd.DataFrame(map_rows).to_csv(ROOT/'inputs/group_mapping_15_29_58.csv', index=False)
(ROOT/'inputs/coarsening_merges.json').write_text(json.dumps(merges, indent=2))

all_rows, contributions, checks = [], [], []
for plot, plot_df in raw.groupby('plot'):
    resources = plot_df.loc[plot_df.role.eq('resource')].copy()
    consumers = plot_df.loc[plot_df.role.eq('consumer')].copy()
    for scenario in ['Original29', 'Coarse15', 'Fine58']:
        rr = resources.copy()
        rr['scenario'] = scenario
        rr['parent_group'] = rr.Group
        rr['dist_mu'] = np.nan
        rr['dist_sd'] = np.nan
        rr['dist_lower'] = -np.inf
        rr['dist_upper'] = np.inf
        all_rows.extend(rr.to_dict('records'))
    baseline = consumers.copy()
    baseline['scenario'] = 'Original29'
    baseline['parent_group'] = baseline.Group
    baseline['dist_mu'] = baseline.MassMean
    baseline['dist_sd'] = baseline.MassSD
    baseline['dist_lower'] = -np.inf
    baseline['dist_upper'] = np.inf
    all_rows.extend(baseline.to_dict('records'))
    for _, row in consumers.iterrows():
        mu, sd = float(row.MassMean), float(row.MassSD)
        biomass_small = float(ndtr(-np.log(10)*sd))
        for side, sign, bfrac in [('small', -1, biomass_small), ('large', 1, 1-biomass_small)]:
            child = row.to_dict()
            child.update(scenario='Fine58', parent_group=row.Group,
                         Group=row.Group+'__'+side, Abbreviation=str(row.Abbreviation)+'_'+side[0],
                         Biomass=float(row.Biomass)*bfrac,
                         MassMean=mu+sign*sd*np.sqrt(2/np.pi),
                         MassSD=sd*np.sqrt(1-2/np.pi),
                         dist_mu=mu, dist_sd=sd,
                         dist_lower=(-np.inf if side=='small' else mu),
                         dist_upper=(mu if side=='small' else np.inf))
            all_rows.append(child)
            contributions.append({'plot': plot,'scenario':'Fine58','group':child['Group'],
                                  'original_group':row.Group,'biomass':child['Biomass'], 'biomass_fraction':bfrac})
    consumers['coarse_group'] = consumers.Group.map(mapping)
    for gid, members in consumers.groupby('coarse_group'):
        b = members.Biomass.to_numpy(float)
        weights = b / b.sum()
        mu = members.MassMean.to_numpy(float)
        sd = members.MassSD.to_numpy(float)
        
        expected_mass = np.exp(np.log(10)*mu + 0.5*(np.log(10)*sd)**2)
        nweights = b/expected_mass
        nweights /= nweights.sum()
        new_mu = float(np.dot(nweights,mu))
        new_var = float(np.dot(nweights,sd**2+(mu-new_mu)**2))
        merged = members.iloc[0].to_dict()
        merged.update(scenario='Coarse15', parent_group=';'.join(members.Group), Group=gid,
                      Abbreviation=gid, Biomass=float(b.sum()), MassMean=new_mu,
                      MassSD=np.sqrt(new_var), dist_mu=new_mu, dist_sd=np.sqrt(new_var),
                      dist_lower=-np.inf,dist_upper=np.inf)
        for col in trait_cols+['PropC','PropN']:
            merged[col] = float(np.dot(weights,members[col].to_numpy(float)))
        all_rows.append(merged)
        for (_, row), fraction in zip(members.iterrows(),weights):
            contributions.append({'plot':plot,'scenario':'Coarse15','group':gid,
                                  'original_group':row.Group,'biomass':row.Biomass,'biomass_fraction':float(fraction)})
    for scenario in ['Original29', 'Coarse15', 'Fine58']:
        sub = [r for r in all_rows if r['plot']==plot and r['scenario']==scenario and r['role']=='consumer']
        checks.append({'plot':plot,'scenario':scenario,'consumer_nodes':len(sub),
                       'total_biomass':sum(r['Biomass'] for r in sub),
                       'carbon_mass':sum(r['Biomass']*r['PropC'] for r in sub),
                       'nitrogen_mass':sum(r['Biomass']*r['PropN'] for r in sub)})

pd.DataFrame(all_rows).to_csv(ROOT/'inputs/resolution_scenario_guilds.csv',index=False)
pd.DataFrame(contributions).to_csv(ROOT/'inputs/scenario_parent_contributions.csv',index=False)
audit = pd.DataFrame(checks)
for field in ['total_biomass','carbon_mass','nitrogen_mass']:
    reference = audit.loc[audit.scenario.eq('Original29')].set_index('plot')[field]
    audit[field+'_relative_error'] = audit[field]/audit['plot'].map(reference)-1
    assert audit[field+'_relative_error'].abs().max()<1e-12
audit.to_csv(ROOT/'results/scenario_conservation_checks.csv',index=False)
print(pd.DataFrame(map_rows)[['coarse_group','coarse_members']].drop_duplicates().to_string(index=False))
print(audit.groupby('scenario').consumer_nodes.agg(['min','max']).to_string())
print('Biomass, C mass and N mass conserved within 1e-12 relative error.')
