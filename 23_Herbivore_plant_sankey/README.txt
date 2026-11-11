HERBIVORE-PLANT FEEDING RELATIONSHIPS

Input: inputs/Feeding_relationships.xlsx, Sheet1, with 60 plant records and
15 herbivore IDs. Cells equal to 1 supply 114 recorded feeding links involving
35 plant records. Blank cells remain unscored.

Three herbivore IDs belong to each group: Heteroptera, Cicadellidae, Orthoptera,
Curculionidae and Chrysomelidae. Each ribbon represents one feeding link;
node widths count links. Plant colours identify botanical families.

Run from this directory:
Rscript code/plot_feeding_sankey.R

Requires R with readxl and ragg. An alternative workbook path can be supplied
as the first argument.

Outputs:
figures/Herbivore_plant_sankey.pdf and .png (Supplementary Figure 6c)
data/Recorded_feeding_links.csv
data/Plant_nodes.csv and data/Herbivore_nodes.csv

Botanical-family sources are listed in Taxonomy_sources.csv.
