#include <TMB.hpp>

/*
 * TMB_eps_sparse.cpp   Model [eps]: occasion effects and an individual random
 * effect.
 *
 *   logit p_ij(e) = tau_j + sigma * e,   e ~ N(0, 1).
 *
 *   - Numerator f(y_i): integrated over the individual effect by the Laplace
 *     approximation (individual_effects ~ N(0, sigma^2) are the random effects).
 *   - Denominator pi: integrated by quadrature (sparse_nodes, sparse_weights).
 *     It is the same for every individual (no covariates).
 *   - No prior or penalty other than the random-effect density.
 *
 * Interface shared by all model files (see R/helpers.R):
 *   probability_at_least_once is REPORTed; population_size is ADREPORTed.
 *   sparse_nodes has one column (the standard-normal node for the effect).
 */

template<class Type>
Type objective_function<Type>::operator()() {

    DATA_MATRIX(y);
    DATA_MATRIX(sparse_nodes);
    DATA_VECTOR(sparse_weights);

    PARAMETER_VECTOR(time_effects);
    PARAMETER_VECTOR(individual_effects);
    PARAMETER(logsigma_individual_effects);

    int n_individuals = y.rows();
    int n_occasions   = y.cols();
    int n_nodes       = sparse_nodes.rows();

    Type sigma_individual_effects = exp(logsigma_individual_effects);

    Type nll  = Type(0.0);
    Type tiny = Type(1e-12);

    // Numerator: Bernoulli likelihood given the individual effect, plus its
    // N(0, sigma^2) density (Laplace-integrated by TMB).
    for (int i = 0; i < n_individuals; i++) {

        nll -= dnorm(individual_effects(i), Type(0.0), sigma_individual_effects, true);

        for (int j = 0; j < n_occasions; j++) {
            Type eta = time_effects(j) + individual_effects(i);
            nll -= dbinom(y(i, j), Type(1.0), invlogit(eta), true);
        }
    }

    // Denominator: probability of being captured at least once, integrated over
    // the individual effect by quadrature.
    Type marginal_probability = Type(0.0);

    for (int s = 0; s < n_nodes; s++) {

        Type probability_no_capture = Type(1.0);

        for (int j = 0; j < n_occasions; j++) {
            Type eta = time_effects(j) + sigma_individual_effects * sparse_nodes(s, 0);
            probability_no_capture *= invlogit(-eta);   // 1 - p_ij.
        }

        Type probability_conditional = Type(1.0) - probability_no_capture;

        // Floors that stay valid on the AD tape (an if-statement would not).
        probability_conditional = CppAD::CondExpLt(
            probability_conditional, tiny, tiny, probability_conditional);

        marginal_probability += sparse_weights(s) * probability_conditional;
    }

    marginal_probability = CppAD::CondExpLt(
        marginal_probability, tiny, tiny, marginal_probability);

    nll += Type(n_individuals) * log(marginal_probability);

    vector<Type> probability_at_least_once(n_individuals);
    probability_at_least_once.fill(marginal_probability);

    Type population_size = (Type(1.0) / probability_at_least_once).sum();

    REPORT(probability_at_least_once);

    ADREPORT(time_effects);
    ADREPORT(sigma_individual_effects);
    ADREPORT(population_size);

    return nll;
}
