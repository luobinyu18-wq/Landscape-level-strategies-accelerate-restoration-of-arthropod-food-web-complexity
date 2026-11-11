#include <Rcpp.h>
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
#include <vector>
#include <numeric>
#include <cmath>

                                                                            
                                                                            
                                                                              
                                                                  
                                                                              
                                                                   

using Rcpp::NumericMatrix;
using Rcpp::NumericVector;

namespace {
double column_total(const std::vector<double>& x, int nr, int column) {
  long double total = 0;
  const int offset = nr * column;
  for (int row = 0; row < nr; ++row) total += x[offset + row];
  return static_cast<double>(total);
}

struct Choice {
  std::vector<int> original_rows;
  std::vector<int> sorted_positions;
  std::vector<double> sorted_probabilities;
  bool valid;
};

Choice prepare_choice(const std::vector<double>& original, int nr, int column,
                      const NumericVector& biomass) {
  Choice choice;
  choice.valid = false;
  long double biomass_sum = 0;
  for (int row = 0; row < nr; ++row) {
    if (original[nr * column + row] > 0) {
      choice.original_rows.push_back(row);
      biomass_sum += biomass[row];
    }
  }
  const int k = choice.original_rows.size();
  if (!k || static_cast<double>(biomass_sum) <= 0) return choice;
  choice.sorted_probabilities.resize(k);
  choice.sorted_positions.resize(k);
                                                                           
                                                                           
  double sample_sum = 0;
  for (int i = 0; i < k; ++i) {
    const double p = biomass[choice.original_rows[i]] / static_cast<double>(biomass_sum);
    choice.sorted_probabilities[i] = p;
    choice.sorted_positions[i] = i;
    if (!std::isfinite(p) || p < 0) return choice;
    if (p > 0) sample_sum += p;
  }
  if (sample_sum <= 0) return choice;
  for (int i = 0; i < k; ++i) choice.sorted_probabilities[i] /= sample_sum;
  revsort(choice.sorted_probabilities.data(), choice.sorted_positions.data(), k);
  choice.valid = true;
  return choice;
}

int draw_resource(const Choice& choice) {
  const int k = choice.original_rows.size();
                                                                      
  if (k == 1 && choice.original_rows[0] != 0)
    Rcpp::stop("incorrect number of probabilities");
  const double u = unif_rand();
  double cumulative = 0;
  int j = 0;
  for (; j < k - 1; ++j) {
    cumulative += choice.sorted_probabilities[j];
    if (u <= cumulative) break;
  }
  return choice.original_rows[choice.sorted_positions[j]];
}
}

// [[Rcpp::export]]
NumericVector original_auc_draws_cpp(const NumericMatrix& adjacency,
                                    const NumericVector& biomass,
                                    double rewiring_prob,
                                    double extinction_threshold,
                                    int nsim) {
  const int nr = adjacency.nrow(), nc = adjacency.ncol();
  if (nr < 1 || nc < 1 || biomass.size() != nr || nsim < 1)
    Rcpp::stop("Invalid matrix, biomass or repetition count.");
  if (!std::isfinite(rewiring_prob) || rewiring_prob < 0 || rewiring_prob > 1 ||
      !std::isfinite(extinction_threshold) || extinction_threshold < 0 || extinction_threshold > 1)
    Rcpp::stop("Invalid probability or extinction threshold.");
  std::vector<double> original(adjacency.begin(), adjacency.end());
  for (double v : original) if (!std::isfinite(v) || v < 0) Rcpp::stop("Invalid adjacency weight.");
  for (double b : biomass) if (!std::isfinite(b) || b < 0) Rcpp::stop("Invalid biomass.");
  std::vector<double> thresholds(nc), initial_sums(nc);
  std::vector<int> initial_row_counts(nr, 0);
  int initial_active_rows = 0;
  for (int row = 0; row < nr; ++row) {
    for (int column = 0; column < nc; ++column)
      initial_row_counts[row] += original[nr * column + row] > 0;
    initial_active_rows += initial_row_counts[row] > 0;
  }
  std::vector<Choice> choices;
  choices.reserve(nc);
  for (int column = 0; column < nc; ++column) {
    initial_sums[column] = column_total(original, nr, column);
    thresholds[column] = initial_sums[column] * extinction_threshold;
    choices.push_back(prepare_choice(original, nr, column, biomass));
  }
  NumericVector values(nsim);
  std::vector<double> network(original.size());
  std::vector<double> current_sums(nc);
  std::vector<int> current_row_counts(nr);
  std::vector<int> order(nr), pool(nr);
  for (int repetition = 0; repetition < nsim; ++repetition) {
    if (repetition % 1000 == 0) Rcpp::checkUserInterrupt();
    std::copy(original.begin(), original.end(), network.begin());
    std::copy(initial_sums.begin(), initial_sums.end(), current_sums.begin());
    std::copy(initial_row_counts.begin(), initial_row_counts.end(), current_row_counts.begin());
    int active_rows = initial_active_rows;
    std::iota(pool.begin(), pool.end(), 0);
    int remaining_pool = nr;
    for (int i = 0; i < nr; ++i) {
      const int j = static_cast<int>(R_unif_index(remaining_pool));
      order[i] = pool[j];
      pool[j] = pool[--remaining_pool];
    }
    int total_roles = 0;
    for (int resource : order) {
                                                                             
                                                                               
                                                                               
      for (int column = 0; column < nc; ++column) {
        if (network[nr * column + resource] > 0) {
          network[nr * column + resource] = 0;
          current_sums[column] = column_total(network, nr, column);
        }
      }
      if (current_row_counts[resource] > 0) --active_rows;
      current_row_counts[resource] = 0;
      int consumers = 0;
      for (int column = 0; column < nc; ++column) {
        const double sum = current_sums[column];
        if (sum > 0 && sum <= thresholds[column] && choices[column].valid &&
            R::runif(0, 1) < rewiring_prob) {
          const int selected = draw_resource(choices[column]);
          if (network[nr * column + selected] == 0) {
            if (current_row_counts[selected] == 0) ++active_rows;
            ++current_row_counts[selected];
          }
          network[nr * column + selected] += 1;
          current_sums[column] = column_total(network, nr, column);
        }
        consumers += current_sums[column] > thresholds[column];
      }
      total_roles += consumers + active_rows;
    }
    values[repetition] = static_cast<double>(total_roles) /
      (static_cast<double>(nr) * (nr + nc));
  }
  return values;
}
