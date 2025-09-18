#ifndef CLUSTERING_DIRICHLET_CLUSTER_H
#define CLUSTERING_DIRICHLET_CLUSTER_H
#include <memory>
#include <set>
#include <vector>


class Clustering {

public:

    typedef std::shared_ptr<Clustering> SharedPtr;

    Clustering(bool Random,int Nm,double alpha,int K_init, std::vector<int> nk_init, std::vector<int> pi_init
                     , std::vector<std::set<int>> Ck_init);

    const std::vector<std::set<int>>& get_Ck() const { return _Ck; }
    int get_K() const { return _K; }
    const std::vector<int>& get_nk() const { return _nk; }
    const std::vector<int>& get_pi() const { return _pi; }
    double get_alpha() const { return _alpha; }


    void set_alpha(double alpha);

    Clustering::SharedPtr generate_prop_cond(int i_m);



private:

    int _K;
    std::vector<int> _nk;
    std::vector<int> _pi;
    std::vector<std::set<int>> _Ck;
    int _Nm;
    double _alpha;

    void _random_init();

};


#endif //CLUSTERING_DIRICHLET_CLUSTER_H