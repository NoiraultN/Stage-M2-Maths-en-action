#include "functions.h"

#include "Output_manager.h"

EM_result EM_n_points(EM EM_v, int n, double eps) {
    double max_loglik=std::numeric_limits<double>::lowest();
    std::vector<double> ll_hist;
    EM::t_t t_v;
    EM::phi_t phi_v;
    for (int i=0;i<n;i++) {
        EM_v.new_starting_point();
        EM_v.compute_clusters(eps);
        double curr_loglik = EM_v.get_likelihood();
        if (curr_loglik>max_loglik) {
            max_loglik = curr_loglik;
            t_v = EM_v.get_cluster_proba();
            ll_hist = EM_v.get_likelihood_history();
            phi_v = EM_v.get_frequencies();
        }
    }
    return EM_result{max_loglik,ll_hist,t_v,phi_v};
}

vect_EM_result EM_several_K(EM EM_v, std::vector<int> K_vect, int n_points, double eps) {
    vect_EM_result results;
    for (int k : K_vect) {
        EM_v.set_n_cluster(k);
        results.push_back(EM_n_points(EM_v, n_points, eps));
        std::cout << "K = " << k << " done" << std::endl;
    }
    return results;
}

void perform_clustering(std::vector<int> K_vect, int n_points, double eps, EM EM_v, int file_id, VAF_data::SharedPtr data, std::string description) {
    OutputManager OutputManager_v;
    std::string filename="../../Results_clustering/EM/Clustering_EM_" + description + "_" + std::to_string(file_id)+".txt";
    OutputManager_v.openOutputFile(filename,data->get_Nm());
    vect_EM_result clustering_results = EM_several_K(EM_v,K_vect,n_points,eps);
    for (int i=0;i<K_vect.size();i++) {
        std::vector<int> pi = clusters_from_t(clustering_results[i].t);
        int N_param = K_vect[i] + data->get_Ns()*K_vect[i];
        double AIC = compute_AIC(N_param,clustering_results[i].loglik);
        OutputManager_v.outputClusters(K_vect[i],clustering_results[i].loglik,AIC,pi);
    }
    OutputManager_v.closeOutputFile();
    OutputManager_v.writeSSM("../../Data_clustering/data_clustering_"+description+"_"+std::to_string(file_id)+".ssm",data->get_V(),data->get_R());
}

std::vector<int> clusters_from_t(EM::t_t t) {
    std::vector<int> pi(t.size(),-1);
    for (int i=0;i<t.size();i++) {
        auto max = std::max_element(t[i].begin(),t[i].end());
        pi[i] = distance(t[i].begin(), max);
    }
    return pi;
}


double logsumexp(std::vector<double> vect_v) {
    if(vect_v.size() > 0 ){
        double maxVal = vect_v[0];
        double sum = 0;

        for (int i = 1 ; i < vect_v.size() ; i++){
            if (vect_v[i] > maxVal){
                maxVal = vect_v[i];
            }
        }

        for (int i = 0; i < vect_v.size() ; i++){
            sum += exp(vect_v[i] - maxVal);
        }
        return log(sum) + maxVal;

    }
    else
    {
        return 0.0;
    }
}

double xlogy(double x, double y) {
    if (x==0) {
        return 0;
    } else {
        return x*log(y);
    }
}

std::vector<double> softmax(std::vector<double> values) {

    double max_val=-std::numeric_limits<double>::max();
    for (double val:values) {
        if (val>max_val) {
            max_val = val;
        }
    }

    std::vector<double> exp_val(values.size(),0);
    double tot_exp=0;
    for (int i=0;i<values.size();i++) {
        exp_val[i] = exp(values[i] - max_val);
        tot_exp += exp_val[i];
    }

    std::vector<double> softmax_val(values.size(),0);
    for (int i=0;i<values.size();i++) {
        softmax_val[i] = exp_val[i]/tot_exp;
    }

    return softmax_val;
}

double compute_AIC(int N_param, double loglik) {
    return 2*N_param - 2*loglik;
}



