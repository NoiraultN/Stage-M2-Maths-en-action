#ifndef EM_H
#define EM_H

#include "lot.h"
#include "VAF_data.h"

class VAF_data;

class EM {

public:

    //axis1: mutation, axis2: cluster
    typedef std::vector<std::vector<double>> t_t;
    //axis1: sample, axis2: cluster
    typedef std::vector<std::vector<double>> phi_t;

    EM(std::string filename, int n_cluster, Lot::SharedPtr lot);
    EM(VAF_data::SharedPtr data, int n_cluster, Lot::SharedPtr lot);
    ~EM();
    void    compute_clusters(double eps);
    void    set_n_cluster(int n_cluster);
    void    set_phi(EM::phi_t phi);
    void    set_p(std::vector<double> p);
    void    new_starting_point();
    t_t     get_cluster_proba();
    phi_t   get_frequencies();
    double  get_likelihood();
    double  get_mixture_likelihood();
    std::vector<double> get_likelihood_history();



private:

    int                 _n_cluster;
    VAF_data::SharedPtr _data;
    t_t                 _t;

    phi_t               _phi;
    std::vector<double> _likelihood_history;
    std::vector<double> _p;
    int                 _Ns;
    int                 _Nm;
    Lot::SharedPtr      _lot;
    double              _expected_log_likelihood();
    double              _mixture_likelihood();
    void                _expectation();
    void                _maximization();
    void                _randomize_phi_p();
    void                _randomize_phi_p_constrained();
    void                _Kmeans_init();

};



#endif //EM_H
