#include "clustering.h"
#include <random>

Clustering::Clustering(bool Random, int Nm, double alpha, int K_init, std::vector<int> nk_init, std::vector<int> pi_init, std::vector<std::set<int> > Ck_init) {
    _Nm = Nm;
    _alpha = alpha;
    if (Random) {
        _random_init();
    } else {
        _K=K_init;
        _pi = std::move(pi_init);
        _nk = std::move(nk_init);
        _Ck = std::move(Ck_init);
    }
}






void Clustering::set_alpha(double alpha) {
    _alpha = alpha;
}


void Clustering::_random_init() {
    _K=1;
    _pi.push_back(0);
    _nk.push_back(1);
    _Ck.push_back({0});

    std::random_device rd;
    std::mt19937 gen(rd());

    for (int i=1;i<_Nm;i++)
    {
        std::vector<double> proba;
        for (int n : _nk) {proba.push_back(n);}
        proba.push_back(_alpha);
        std::discrete_distribution<> d(proba.begin(),proba.end());

        int k=d(gen);

        if (k==_K)
        {
            _K++;
            _nk.push_back(1);
            _Ck.push_back({i});
        }else
        {
            _nk[k]++;
            _Ck[k].insert(i);
        }
        _pi.push_back(k);
    }
}


Clustering::SharedPtr Clustering::generate_prop_cond(int i_m) {

    int Kprop = _K;
    std::vector<int> nkprop=_nk,piprop=_pi;
    std::vector<std::set<int>> Ckprop(_Ck);

    //Remove mutation i_mfrom cluster
    if (nkprop[piprop[i_m]]==1)
    {
        nkprop.erase(nkprop.begin() + piprop[i_m]);
        Kprop--;
        Ckprop.erase(Ckprop.begin() + piprop[i_m]);
        for (int i=0;i<piprop.size();i++)
        {
            if (piprop[i]>piprop[i_m])
            {
                piprop[i]--;
            }
        }
    }else
    {
        nkprop[piprop[i_m]]--;
        Ckprop[piprop[i_m]].erase(i_m);
    }

    std::uniform_int_distribution<int> distrib_unif_int(0,Kprop);

    std::random_device rd;
    std::mt19937 gen(rd());

    //Assign i_m to cluster
    int k=distrib_unif_int(gen);

    if (k==Kprop)
    {
        Kprop++;
        nkprop.push_back(1);
        Ckprop.push_back({i_m});
    }else
    {
        nkprop[k]++;
        Ckprop[k].insert(i_m);
    }
    piprop[i_m] = k;

    return std::make_shared<Clustering>(false,_Nm,_alpha,Kprop,nkprop,piprop,Ckprop);
}



