#ifndef CLUSTERING_MIXTURE_FUNCTIONS_H
#define CLUSTERING_MIXTURE_FUNCTIONS_H
#include "EM.h"

struct EM_result {
    double loglik{};
    std::vector<double> loglik_history{};
    EM::t_t t{};
    EM::phi_t phi{};
};

typedef std::vector<EM_result> vect_EM_result;

EM_result EM_n_points(EM EM_v, int n, double eps);
vect_EM_result EM_several_K(std::vector<int> K_vect, int n_points);
void perform_clustering(std::vector<int> K_vect, int n_points, double eps, EM EM_v, int file_id, VAF_data::SharedPtr data, std::string description);
std::vector<int> clusters_from_t(EM::t_t t);
double logsumexp(std::vector<double> vect_v);
double xlogy(double x, double y);
std::vector<double> softmax(std::vector<double> values);
double compute_AIC(int N_param, double loglik);


#endif //CLUSTERING_MIXTURE_FUNCTIONS_H