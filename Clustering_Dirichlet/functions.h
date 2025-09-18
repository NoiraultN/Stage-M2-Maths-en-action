#ifndef REPOSITORY_CODE_RAPPORT_FUNCTIONS_H
#define REPOSITORY_CODE_RAPPORT_FUNCTIONS_H

#include "clustering.h"
#include "VAF_data.h"


struct Clustering_result {
    Clustering::SharedPtr Clust;
    double LL{};
    std::vector<double> LL_hist{};
};

double cdf(double x, double mu, double sigma);
double log_lik(VAF_data::SharedPtr data, Clustering::SharedPtr Clustering_v, double a, double b);

Clustering_result Sample_cluster(Clustering::SharedPtr Clustering_v, VAF_data::SharedPtr data, int n_step, double sigma_alpha,double a, double b);

#endif //REPOSITORY_CODE_RAPPORT_FUNCTIONS_H