// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <vector>

using namespace Rcpp;

namespace {

struct SgdToken {
  int variable;
  int kind;
  double cut;
  int level;
};

inline double soft_threshold(const double value, const double threshold) {
  if (value > threshold) return value - threshold;
  if (value < -threshold) return value + threshold;
  return 0.0;
}

inline double bounded_exp(const double value, const double max_eta) {
  return std::exp(std::max(-745.0, std::min(max_eta, value)));
}

struct SgdTokenData {
  int n;
  int p;
  int d;
  std::vector<std::vector<SgdToken> > columns;
};

SgdTokenData prepare_tokens(const NumericMatrix& numeric_data,
                            const IntegerMatrix& categorical_data,
                            const IntegerVector& token_offsets,
                            const IntegerVector& token_variable,
                            const IntegerVector& token_kind,
                            const NumericVector& token_cut,
                            const IntegerVector& token_level) {
  SgdTokenData out;
  out.n = numeric_data.nrow();
  out.d = numeric_data.ncol();
  out.p = token_offsets.size() - 1;
  const int ntoken = token_variable.size();
  if (out.n < 1 || out.d < 1 || out.p < 1 ||
      categorical_data.nrow() != out.n || categorical_data.ncol() != out.d ||
      token_offsets[0] != 0 || token_offsets[out.p] != ntoken ||
      token_kind.size() != ntoken || token_cut.size() != ntoken ||
      token_level.size() != ntoken) {
    stop("Invalid token dimensions.");
  }
  out.columns.resize(out.p);
  for (int j = 0; j < out.p; ++j) {
    if (token_offsets[j + 1] <= token_offsets[j]) stop("Empty token column.");
    std::vector<unsigned char> seen(out.d, 0);
    for (int at = token_offsets[j]; at < token_offsets[j + 1]; ++at) {
      const int variable = token_variable[at];
      const int kind = token_kind[at];
      if (variable < 0 || variable >= out.d || kind < 0 || kind > 1 ||
          seen[variable]) stop("Invalid token metadata.");
      seen[variable] = 1;
      out.columns[j].push_back({variable, kind, token_cut[at], token_level[at]});
    }
  }
  return out;
}

inline bool active(const std::vector<SgdToken>& tokens,
                   const NumericMatrix& numeric_data,
                   const IntegerMatrix& categorical_data,
                   const int row) {
  for (const SgdToken& token : tokens) {
    if (token.kind == 0) {
      const double value = numeric_data(row, token.variable);
      if (!std::isfinite(value) || value < token.cut) return false;
    } else {
      const int value = categorical_data(row, token.variable);
      if (value == NA_INTEGER || value != token.level) return false;
    }
  }
  return true;
}

void linear_predictor(const SgdTokenData& tokens,
                      const NumericMatrix& numeric_data,
                      const IntegerMatrix& categorical_data,
                      const NumericVector& offset,
                      const std::vector<double>& beta,
                      const double intercept,
                      const std::vector<int>& rows,
                      std::vector<double>& eta) {
  eta.resize(rows.size());
  for (size_t k = 0; k < rows.size(); ++k)
    eta[k] = offset[rows[k]] + intercept;
  for (int j = 0; j < tokens.p; ++j) {
    if (beta[j] == 0.0) continue;
    for (size_t k = 0; k < rows.size(); ++k)
      if (active(tokens.columns[j], numeric_data, categorical_data, rows[k]))
        eta[k] += beta[j];
  }
}

void gradient_on_rows(const SgdTokenData& tokens,
                      const NumericMatrix& numeric_data,
                      const IntegerMatrix& categorical_data,
                      const NumericVector& y,
                      const NumericVector& offset,
                      const std::vector<double>& beta,
                      const double intercept,
                      const std::vector<int>& rows,
                      const double max_eta,
                      std::vector<double>& gradient,
                      double& intercept_gradient,
                      double* loss = nullptr) {
  std::vector<double> eta;
  linear_predictor(tokens, numeric_data, categorical_data, offset, beta,
                   intercept, rows, eta);
  std::vector<double> residual(rows.size());
  intercept_gradient = 0.0;
  double loss_sum = 0.0;
  for (size_t k = 0; k < rows.size(); ++k) {
    const double mean = bounded_exp(eta[k], max_eta);
    residual[k] = mean - y[rows[k]];
    intercept_gradient += residual[k];
    loss_sum += mean - y[rows[k]] * eta[k];
  }
  const double inverse_size = 1.0 / static_cast<double>(rows.size());
  intercept_gradient *= inverse_size;
  gradient.assign(tokens.p, 0.0);
  for (int j = 0; j < tokens.p; ++j) {
    double sum = 0.0;
    for (size_t k = 0; k < rows.size(); ++k)
      if (active(tokens.columns[j], numeric_data, categorical_data, rows[k]))
        sum += residual[k];
    gradient[j] = sum * inverse_size;
  }
  if (loss != nullptr) *loss = loss_sum * inverse_size;
}

double maximum_kkt(const std::vector<double>& gradient,
                   const double intercept_gradient,
                   const std::vector<double>& beta,
                   const NumericVector& penalty_factor,
                   const double lambda,
                   const bool include_intercept) {
  double answer = include_intercept ? std::abs(intercept_gradient) : 0.0;
  for (size_t j = 0; j < gradient.size(); ++j) {
    double violation;
    if (penalty_factor[j] == 0.0) {
      violation = std::abs(gradient[j]);
    } else if (beta[j] > 1e-12) {
      violation = std::abs(gradient[j] + lambda * penalty_factor[j]);
    } else if (beta[j] < -1e-12) {
      violation = std::abs(gradient[j] - lambda * penalty_factor[j]);
    } else {
      violation = std::max(0.0, std::abs(gradient[j]) -
                                  lambda * penalty_factor[j]);
    }
    answer = std::max(answer, violation);
  }
  return answer;
}

double automatic_learning_rate(const SgdTokenData& tokens,
                               const NumericMatrix& numeric_data,
                               const IntegerMatrix& categorical_data,
                               const NumericVector& offset,
                               const std::vector<double>& beta,
                               const double intercept,
                               const std::vector<int>& rows,
                               const bool include_intercept,
                               const double max_eta,
                               const NumericVector& penalty_factor,
                               const bool only_unpenalized) {
  std::vector<double> eta;
  linear_predictor(tokens, numeric_data, categorical_data, offset, beta,
                   intercept, rows, eta);
  double curvature_bound = 0.0;
  for (size_t k = 0; k < rows.size(); ++k) {
    int active_count = include_intercept ? 1 : 0;
    for (int j = 0; j < tokens.p; ++j)
      if ((!only_unpenalized || penalty_factor[j] == 0.0) &&
          active(tokens.columns[j], numeric_data, categorical_data, rows[k]))
        ++active_count;
    curvature_bound += bounded_exp(eta[k], max_eta) * active_count;
  }
  curvature_bound /= static_cast<double>(rows.size());
  return 0.5 / std::max(1.0, curvature_bound);
}

} // namespace

// Exact token gradient for validation and diagnostics; no HAL matrix is built.
// [[Rcpp::export]]
List hal_token_gradient_cpp(NumericMatrix numeric_data,
                            IntegerMatrix categorical_data,
                            IntegerVector token_offsets,
                            IntegerVector token_variable,
                            IntegerVector token_kind,
                            NumericVector token_cut,
                            IntegerVector token_level,
                            NumericVector y,
                            NumericVector offset,
                            NumericVector beta,
                            double intercept = 0.0,
                            Nullable<IntegerVector> rows = R_NilValue,
                            double max_eta = 30.0) {
  SgdTokenData tokens = prepare_tokens(
    numeric_data, categorical_data, token_offsets, token_variable, token_kind,
    token_cut, token_level);
  if (y.size() != tokens.n || offset.size() != tokens.n || beta.size() != tokens.p)
    stop("Mismatched gradient dimensions.");
  std::vector<int> use_rows;
  if (rows.isNotNull()) {
    IntegerVector supplied(rows);
    use_rows.reserve(supplied.size());
    for (int value : supplied) {
      if (value < 1 || value > tokens.n) stop("Invalid gradient row index.");
      use_rows.push_back(value - 1);
    }
  } else {
    use_rows.resize(tokens.n);
    std::iota(use_rows.begin(), use_rows.end(), 0);
  }
  if (use_rows.empty()) stop("The gradient row set is empty.");
  std::vector<double> beta_use(beta.begin(), beta.end()), gradient;
  double intercept_gradient, loss;
  gradient_on_rows(tokens, numeric_data, categorical_data, y, offset, beta_use,
                   intercept, use_rows, max_eta, gradient,
                   intercept_gradient, &loss);
  return List::create(_["gradient"] = wrap(gradient),
                      _["intercept_gradient"] = intercept_gradient,
                      _["loss"] = loss);
}

// Mini-batch proximal SGD for a tokenized Poisson HAL path.
// [[Rcpp::export]]
List hal_token_sgd_cpp(NumericMatrix numeric_data,
                       IntegerMatrix categorical_data,
                       IntegerVector token_offsets,
                       IntegerVector token_variable,
                       IntegerVector token_kind,
                       NumericVector token_cut,
                       IntegerVector token_level,
                       NumericVector y,
                       NumericVector offset,
                       NumericVector lambda,
                       NumericVector penalty_factor,
                       bool intercept = true,
                       int batch_size = 256,
                       double learning_rate = NA_REAL,
                       double learning_rate_decay = 0.01,
                       int max_epochs = 1000,
                       double tol = 1e-4,
                       int seed = 1,
                       int kkt_every = 5,
                       double max_eta = 30.0,
                       double max_gradient_norm = 1e4) {
  SgdTokenData tokens = prepare_tokens(
    numeric_data, categorical_data, token_offsets, token_variable, token_kind,
    token_cut, token_level);
  const int n = tokens.n, p = tokens.p, nlambda = lambda.size();
  if (y.size() != n || offset.size() != n || penalty_factor.size() != p ||
      nlambda < 1) stop("Invalid SGD dimensions.");
  if (batch_size < 1 || max_epochs < 1 || kkt_every < 1 || !(tol > 0.0) ||
      learning_rate_decay < 0.0 || !(max_eta > 0.0) ||
      !(max_gradient_norm > 0.0)) stop("Invalid SGD controls.");
  batch_size = std::min(batch_size, n);
  double fixed_learning_rate = learning_rate;
  if (!NumericVector::is_na(fixed_learning_rate)) {
    if (!std::isfinite(fixed_learning_rate) || fixed_learning_rate <= 0.0)
      stop("`learning_rate` must be positive and finite.");
  }
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(y[i]) || y[i] < 0.0 || !std::isfinite(offset[i]))
      stop("Invalid response or offset.");
  }
  for (int j = 0; j < p; ++j)
    if (!std::isfinite(penalty_factor[j]) || penalty_factor[j] < 0.0)
      stop("Invalid penalty factor.");
  for (int k = 0; k < nlambda; ++k)
    if (!std::isfinite(lambda[k]) || lambda[k] < 0.0 ||
        (k > 0 && lambda[k] > lambda[k - 1]))
      stop("`lambda` must be finite, nonnegative, and decreasing.");

  std::vector<double> beta(p, 0.0);
  double intercept_value = 0.0;
  if (intercept) {
    double events = std::accumulate(y.begin(), y.end(), 0.0);
    double exposure = 0.0;
    for (double value : offset) exposure += bounded_exp(value, max_eta);
    if (events > 0.0 && exposure > 0.0)
      intercept_value = std::log(events / exposure);
  }

  NumericMatrix beta_path(p, nlambda);
  NumericVector intercept_path(nlambda), objective_path(nlambda),
    loss_path(nlambda), penalty_path(nlambda), kkt_path(nlambda),
    initial_learning_rate(nlambda);
  IntegerVector epochs(nlambda);
  LogicalVector converged(nlambda);
  List kkt_history(nlambda), objective_history(nlambda);
  std::vector<int> all_rows(n);
  std::iota(all_rows.begin(), all_rows.end(), 0);
  std::mt19937 generator(static_cast<std::mt19937::result_type>(seed));

  for (int path_index = 0; path_index < nlambda; ++path_index) {
    checkUserInterrupt();
    const double lambda_value = lambda[path_index];
    const double base_learning_rate = std::isfinite(fixed_learning_rate) ?
      fixed_learning_rate : automatic_learning_rate(
        tokens, numeric_data, categorical_data, offset, beta,
        intercept_value, all_rows, intercept, max_eta, penalty_factor,
        lambda_value > 1e20);
    initial_learning_rate[path_index] = base_learning_rate;
    std::vector<double> kkt_trace, objective_trace;
    bool path_converged = false;
    int completed_epochs = 0;

    for (int epoch = 1; epoch <= max_epochs; ++epoch) {
      if (epoch % 10 == 0) checkUserInterrupt();
      std::shuffle(all_rows.begin(), all_rows.end(), generator);
      const double step = base_learning_rate /
        (1.0 + learning_rate_decay * static_cast<double>(epoch - 1));
      for (int begin = 0; begin < n; begin += batch_size) {
        const int end = std::min(n, begin + batch_size);
        std::vector<int> batch(all_rows.begin() + begin, all_rows.begin() + end);
        std::vector<double> gradient;
        double intercept_gradient;
        gradient_on_rows(tokens, numeric_data, categorical_data, y, offset,
                         beta, intercept_value, batch, max_eta, gradient,
                         intercept_gradient);

        double squared_norm = intercept ?
          intercept_gradient * intercept_gradient : 0.0;
        for (double value : gradient) squared_norm += value * value;
        const double norm = std::sqrt(squared_norm);
        const double gradient_scale = norm > max_gradient_norm ?
          max_gradient_norm / norm : 1.0;
        if (intercept)
          intercept_value -= step * gradient_scale * intercept_gradient;
        for (int j = 0; j < p; ++j) {
          const double candidate = beta[j] - step * gradient_scale * gradient[j];
          beta[j] = penalty_factor[j] > 0.0 ?
            soft_threshold(candidate, step * lambda_value * penalty_factor[j]) :
            candidate;
          if (!std::isfinite(beta[j])) stop("Nonfinite SGD coefficient update.");
        }
        if (!std::isfinite(intercept_value)) stop("Nonfinite SGD intercept update.");
      }
      completed_epochs = epoch;

      if (epoch == 1 || epoch % kkt_every == 0 || epoch == max_epochs) {
        std::vector<double> full_gradient;
        double full_intercept_gradient, full_loss;
        gradient_on_rows(tokens, numeric_data, categorical_data, y, offset,
                         beta, intercept_value, all_rows, max_eta,
                         full_gradient, full_intercept_gradient, &full_loss);
        double penalty = 0.0;
        for (int j = 0; j < p; ++j)
          penalty += lambda_value * penalty_factor[j] * std::abs(beta[j]);
        const double objective = full_loss + penalty;
        const double kkt = maximum_kkt(full_gradient, full_intercept_gradient,
                                       beta, penalty_factor, lambda_value,
                                       intercept);
        kkt_trace.push_back(kkt);
        objective_trace.push_back(objective);
        if (!std::isfinite(objective) || !std::isfinite(kkt))
          stop("Nonfinite SGD convergence diagnostic.");
        if (kkt <= tol) {
          path_converged = true;
          break;
        }
      }
    }

    std::vector<double> full_gradient;
    double full_intercept_gradient, full_loss;
    gradient_on_rows(tokens, numeric_data, categorical_data, y, offset, beta,
                     intercept_value, all_rows, max_eta, full_gradient,
                     full_intercept_gradient, &full_loss);
    double penalty = 0.0;
    for (int j = 0; j < p; ++j) {
      beta_path(j, path_index) = beta[j];
      penalty += lambda_value * penalty_factor[j] * std::abs(beta[j]);
    }
    intercept_path[path_index] = intercept_value;
    loss_path[path_index] = full_loss;
    penalty_path[path_index] = penalty;
    objective_path[path_index] = full_loss + penalty;
    kkt_path[path_index] = maximum_kkt(
      full_gradient, full_intercept_gradient, beta, penalty_factor,
      lambda_value, intercept);
    epochs[path_index] = completed_epochs;
    converged[path_index] = path_converged || kkt_path[path_index] <= tol;
    kkt_history[path_index] = wrap(kkt_trace);
    objective_history[path_index] = wrap(objective_trace);
  }

  return List::create(
    _["beta"] = beta_path, _["a0"] = intercept_path,
    _["lambda"] = lambda, _["loss"] = loss_path,
    _["penalty"] = penalty_path, _["objective"] = objective_path,
    _["max_kkt"] = kkt_path, _["epochs"] = epochs,
    _["converged"] = converged,
    _["initial_learning_rate"] = initial_learning_rate,
    _["kkt_history"] = kkt_history,
    _["objective_history"] = objective_history);
}
