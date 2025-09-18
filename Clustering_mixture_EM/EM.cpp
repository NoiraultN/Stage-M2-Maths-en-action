#include "EM.h"
#include "VAF_data.h"
#include <cmath>
#include "functions.h"
#include "Kmeans.h"


EM::EM(std::string filename, int n_cluster, Lot::SharedPtr lot) {
    VAF_data::SharedPtr data(new VAF_data(filename));
    _data = data;
    _Ns = data->get_Ns();
    _Nm = data->get_Nm();
    _n_cluster = n_cluster;
    _t = t_t(_Nm,std::vector<double>(_n_cluster,0));
    _phi = phi_t(_Ns,std::vector<double>(_n_cluster,0));
    _p = std::vector<double>(_n_cluster,0);
    _lot = lot;
}

EM::EM(VAF_data::SharedPtr data, int n_cluster, Lot::SharedPtr lot) {
    _data = data;
    _Ns = data->get_Ns();
    _Nm = data->get_Nm();
    _n_cluster = n_cluster;
    _t = t_t(_Nm,std::vector<double>(_n_cluster,0));
    _phi = phi_t(_Ns,std::vector<double>(_n_cluster,0));
    _p = std::vector<double>(_n_cluster,0);
    _lot = lot;
}

EM::~EM() {
}


void EM::set_n_cluster(int n_cluster) {
    _n_cluster = n_cluster;
    new_starting_point();
}


EM::t_t EM::get_cluster_proba() {
    return _t;
}


EM::phi_t EM::get_frequencies() {
    return _phi;
}



void EM::new_starting_point() {
    _likelihood_history.clear();
    _Kmeans_init();
}


void EM::_Kmeans_init() {
    Kmeans Kmeans_v(_data, _n_cluster, _lot);
    Kmeans_v.compute_clusters(100);
    _phi = Kmeans_v.get_centroids_T();
    std::vector<int> pi = Kmeans_v.get_clusters();

    _p = std::vector<double>(_n_cluster,0);
    double quantum=1./_Nm;
    for (int i=0;i<_Nm;i++) {
        _p[pi[i]] += quantum;
    }
    int test=0;
}


double EM::get_likelihood() {
    assert(!_likelihood_history.empty());
    return _likelihood_history.back();
}


std::vector<double> EM::get_likelihood_history() {
    return _likelihood_history;
}


double EM::_mixture_likelihood() {
    double loglik=0;
    for (int i=0;i<_Nm;i++) {
        std::vector<double> k_terms_log(_n_cluster,0);
        for (int k=0;k<_n_cluster;k++) {
            double sum_s_term=0;
            for (int s=0;s<_Ns;s++) {
                sum_s_term += lgamma(_data->get_V()[i][s]+_data->get_R()[i][s]+1);
                sum_s_term -= lgamma(_data->get_V()[i][s]+1);
                sum_s_term -= lgamma(_data->get_R()[i][s]+1);
                sum_s_term += xlogy(_data->get_V()[i][s],_phi[s][k]);
                sum_s_term += xlogy(_data->get_R()[i][s],1-_phi[s][k]);
            }
            k_terms_log[k] = log(_p[k]) + sum_s_term;
        }
        loglik += logsumexp(k_terms_log);
    }
    return loglik;
}



double EM::_expected_log_likelihood()
{
    double loglik=0;
    for (int k=0;k<_n_cluster;k++) {
        for (int i=0;i<_Nm;i++) {
            double sum_s_term=0;
            for (int s=0;s<_Ns;s++) {
                sum_s_term += lgamma(_data->get_V()[i][s]+_data->get_R()[i][s]+1);
                sum_s_term -= lgamma(_data->get_V()[i][s]+1);
                sum_s_term -= lgamma(_data->get_R()[i][s]+1);
                sum_s_term += xlogy(_data->get_V()[i][s],_phi[s][k]);
                sum_s_term += xlogy(_data->get_R()[i][s],1-_phi[s][k]);
            }
            loglik += _t[i][k]*(log(_p[k])+sum_s_term);
        }
    }

    return loglik;
}


void EM::_expectation() {

    t_t t(_Nm,std::vector<double>(_n_cluster,0));

    for (int i=0;i<_Nm;i++) {
        std::vector<double> log_t_i_unnorm(_n_cluster,0);
        for (int k=0;k<_n_cluster;k++) {
            double s_term;
            for (int s=0;s<_Ns;s++) {
                s_term=0;
                s_term += lgamma(_data->get_V()[i][s]+_data->get_R()[i][s]+1);
                s_term -= lgamma(_data->get_V()[i][s]+1);
                s_term -= lgamma(_data->get_R()[i][s]+1);
                s_term += xlogy(_data->get_V()[i][s],_phi[s][k]);
                s_term += xlogy(_data->get_R()[i][s],1-_phi[s][k]);
                log_t_i_unnorm[k] += s_term;
            }
            log_t_i_unnorm[k] += log(_p[k]);
        }
        t[i] = softmax(log_t_i_unnorm);
    }

    _t = t;
}


void EM::_maximization() {

    //const double eps = 0;

    for (int k=0;k<_n_cluster;k++) {
        double sumtk_over_i=0;
        for (int i=0;i<_Nm;i++) {
            sumtk_over_i += _t[i][k];
        }
        _p[k] = sumtk_over_i/_Nm;
        for (int s=0;s<_Ns;s++) {
            double sumVstk_over_i=0;
            double sumVspRstk_over_i=0;
            for (int i=0;i<_Nm;i++) {
                sumVstk_over_i += _t[i][k]*_data->get_V()[i][s];
                sumVspRstk_over_i += _t[i][k]*(_data->get_V()[i][s]+_data->get_R()[i][s]);
            }
            _phi[s][k] = sumVstk_over_i/sumVspRstk_over_i;
        }
    }
}


void EM::_randomize_phi_p() {

    for (int s=0;s<_Ns;s++) {
        for (int k=0;k<_n_cluster;k++) {
            _phi[s][k] = 0.3 + 0.4*_lot->uniform();
        }
    }

    double p_sum = 0;
    for (int k=0;k<_n_cluster;k++) {
        double u = _lot->uniform();
        _p[k] = u;
        p_sum += u;
    }

    for (int k=0;k<_n_cluster;k++) {
        _p[k] /= p_sum;
    }
}


void EM::_randomize_phi_p_constrained() {

    std::vector<double> min_freq(_Ns,1);
    std::vector<double> max_freq(_Ns,0);

    double curr_freq;
    for (int i=0;i<_Nm;i++) {
        for (int s=0;s<_Ns;s++) {
            curr_freq = double(_data->get_V()[i][s])/(_data->get_V()[i][s]+_data->get_R()[i][s]);
            if (curr_freq<min_freq[s]) {
                min_freq[s] = curr_freq;
            }
            if (curr_freq>max_freq[s]) {
                max_freq[s] = curr_freq;
            }
        }
    }

    for (int s=0;s<_Ns;s++) {
        for (int k=0;k<_n_cluster;k++) {
            _phi[s][k] = min_freq[s] + (max_freq[s]-min_freq[s])*_lot->uniform();
        }
    }

    double p_sum = 0;
    for (int k=0;k<_n_cluster;k++) {
        double u = _lot->uniform();
        _p[k] = u;
        p_sum += u;
    }

    for (int k=0;k<_n_cluster;k++) {
        _p[k] /= p_sum;
    }
}


void EM::compute_clusters(double eps) {
    new_starting_point();
    _likelihood_history.push_back(_mixture_likelihood());
    _expectation();
    _maximization();
    double prev_loglik = _likelihood_history.back();
    _likelihood_history.push_back(_mixture_likelihood());
    while (std::abs(_likelihood_history.back() - prev_loglik) > eps) {
        assert(_likelihood_history.back() - prev_loglik>0);
        _expectation();
        _maximization();
        prev_loglik = _likelihood_history.back();
        _likelihood_history.push_back(_mixture_likelihood());
    }
    assert(prev_loglik - _likelihood_history.back() < eps);
}



