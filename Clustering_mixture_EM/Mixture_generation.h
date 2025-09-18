#ifndef CLUSTERING_MIXTURE_EM_MIXTURE_GENERATION_H
#define CLUSTERING_MIXTURE_EM_MIXTURE_GENERATION_H

#include "VAF_data.h"
#include "EM.h"
#include "lot.h"
#include "Output_manager.h"

class Mixture_generation {

public:

    Mixture_generation(Lot::SharedPtr lot,int Nm,int Ns,int n_cluster);
    ~Mixture_generation();
    void generate_data(int N, bool poisson);
    void set_phi(EM::phi_t phi);
    void set_p(std::vector<double> p);
    int get_n_cluster_eff();
    void randomize_phi();
    void randomize_p();
    VAF_data::SharedPtr get_read_data();
    void save_true_clusters(int file_id,std::string description);


private:

    Lot::SharedPtr _lot;
    EM::phi_t _phi;
    VAF_data::VAF_table_t _V;
    VAF_data::VAF_table_t _R;
    int _Nm;
    int _Ns;
    std::vector<int> _pi;
    int _n_cluster;
    int _n_cluster_eff;
    std::vector<double> _p;


};


#endif //CLUSTERING_MIXTURE_EM_MIXTURE_GENERATION_H