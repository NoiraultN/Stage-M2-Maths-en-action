#include "Mixture_generation.h"

#include <set>

Mixture_generation::Mixture_generation(Lot::SharedPtr lot, int Nm, int Ns, int n_cluster) {
    _lot = lot;
    _Nm = Nm;
    _Ns = Ns;
    _n_cluster = n_cluster;
    _pi = std::vector<int>(_Nm,0);
    _phi = std::vector<std::vector<double>>(_Ns,std::vector<double>(_n_cluster,0));
    _p = std::vector<double>(_n_cluster,0);
}


Mixture_generation::~Mixture_generation() = default;


void Mixture_generation::set_p(std::vector<double> p) {
    _p = p;
}


void Mixture_generation::set_phi(EM::phi_t phi) {
    _phi = phi;
}


void Mixture_generation::randomize_p() {
    std::vector<double> unif_num(_n_cluster,0);
    double sum_unif=0;
    for (int k=0;k<_n_cluster;k++) {
        unif_num[k] = _lot->uniform();
        sum_unif += unif_num[k];
    }

    for (int k=0;k<_n_cluster;k++) {
        _p[k] = unif_num[k]/sum_unif;
    }
}


void Mixture_generation::randomize_phi() {
    for (int s=0;s<_Ns;s++) {
        for (int k=0;k<_n_cluster;k++) {
            _phi[s][k] = _lot->uniform();
        }
    }
}


void Mixture_generation::generate_data(int N, bool poisson) {
    VAF_data::VAF_table_t V,R;
    int pop_size=N;

    if (_phi.empty()) {
        randomize_phi();
    }

    if (_p.empty()) {
        randomize_p();
    }

    for (int i=0;i<_Nm;i++) {
            _pi[i] = _lot->discrete(_p);
    }

    _n_cluster_eff = std::set( _pi.begin(), _pi.end() ).size();

    for (int i=0;i<_Nm;i++)
    {
        std::vector<int> V_i,R_i;
        for (int s=0;s<_Ns;s++)
        {
            if (poisson)
            {
                pop_size = _lot->poisson(N);
            }
            int V_i_s = _lot->binomial(pop_size,_phi[s][_pi[i]]);
            V_i.push_back(V_i_s);
            R_i.push_back(pop_size-V_i_s);
        }
        V.push_back(V_i);
        R.push_back(R_i);
    }

    _V = V;
    _R = R;
}


VAF_data::SharedPtr Mixture_generation::get_read_data() {
    return VAF_data::SharedPtr(new VAF_data(_V,_R));
}


void Mixture_generation::save_true_clusters(int file_id, std::string description) {
    OutputManager OutputManager_v;
    std::string filename="../../Results_clustering/Ground_truth/True_clustering_" + description + "_" + std::to_string(file_id)+".txt";
    OutputManager_v.openOutputFile(filename,_Nm);
    OutputManager_v.outputClusters(_n_cluster_eff,0,0,_pi);
    OutputManager_v.closeOutputFile();
}


int Mixture_generation::get_n_cluster_eff() {
    return _n_cluster_eff;
}



