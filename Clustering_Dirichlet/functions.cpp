#include "functions.h"

#include <cmath>
#include <random>
#include <vector>



double cdf(double x, double mu, double sigma)
{
    return 0.5 * (1 + std::erf((x - mu) / (sigma * sqrt(2.))));
}



double log_lik(VAF_data::SharedPtr data, Clustering::SharedPtr Clustering_v, double a, double b)
{
    if (Clustering_v->get_alpha()<=0)
    {
        return -std::numeric_limits<double>::max();
    }

    auto V = data->get_V();
    auto R = data->get_R();
    auto K = Clustering_v->get_K();
    auto nk = Clustering_v->get_nk();
    auto pi = Clustering_v->get_pi();
    auto Ck = Clustering_v->get_Ck();
    auto alpha = Clustering_v->get_alpha();

    double prior;
    prior = K*log(alpha) + alpha*log(b) + (a-1)*log(alpha) - b*alpha - lgamma(a);
    for (int i=0; i<nk.size(); i++)
    {
        prior += lgamma(nk[i]+1);
    }
    for (int i=0;i<pi.size();i++)
    {
        prior -= log(alpha+i);
    }

    double beta_term=0;
    double log_binom_coeff=0;
    for (int k=0;k<K;k++)
    {
        for (int s=0;s<V[0].size();s++)
        {
            int Vks=0,Rks=0;
            auto Ck_ind = Ck[k];
            for (int i_m : Ck_ind)
            {
                Vks += V[i_m][s];
                Rks += R[i_m][s];
                log_binom_coeff += lgamma(V[i_m][s]+R[i_m][s]+1)-lgamma(V[i_m][s]+1) - lgamma(R[i_m][s]+1);
            }
            beta_term += lgamma(1+Vks)+lgamma(1+Rks)-lgamma(2+Vks+Rks);
        }

    }

    return prior+beta_term+log_binom_coeff;
}



Clustering_result Sample_cluster(Clustering::SharedPtr Clustering_v, VAF_data::SharedPtr data, int n_step, double sigma_alpha,double a, double b)
{
    auto Curr_Clust = std::make_shared<Clustering>(*Clustering_v);
    auto Clust_star = std::make_shared<Clustering>(*Clustering_v);
    double LL_star = log_lik(data,Clust_star,a,b);
    std::vector<double> LL_list={LL_star};

    std::random_device rd;
    std::mt19937 g(rd());
    std::uniform_real_distribution<> dis_unif(0, 1);
    std::normal_distribution<double> dis_norm(0,sigma_alpha);

    for (int i=0;i<n_step;i++)
    {
        std::vector<int> mutations;
        for (int j=0;j<data->get_V().size();j++){mutations.push_back(j);}
        shuffle(mutations.begin(), mutations.end(), g);
        for (int i_m : mutations)
        {
            Clustering::SharedPtr Clust_prop = Curr_Clust->generate_prop_cond(i_m);
            double LL_prop=log_lik(data,Clust_prop,a,b);
            double acc=exp(LL_prop-LL_list.back())*(Clustering_v->get_K()+1)/(Clust_prop->get_K()+1);
            if (dis_unif(g)<acc)
            {
                Curr_Clust = Clust_prop;
                LL_list.push_back(LL_prop);
                if (LL_prop>LL_star)
                {
                    Clust_star = std::make_shared<Clustering>(*Curr_Clust);
                    LL_star = LL_prop;
                }
            }else
            {
                LL_list.push_back(LL_list.back());
            }


            Clustering::SharedPtr Clust_prop_alpha = std::make_shared<Clustering>(*Curr_Clust);
            Clust_prop_alpha->set_alpha(Clustering_v->get_alpha()+dis_norm(g));
            while (Clust_prop_alpha->get_alpha()<=0)
            {
                Clust_prop_alpha->set_alpha(Clustering_v->get_alpha()+dis_norm(g));
            }
            LL_prop = log_lik(data,Clust_prop_alpha,a,b);
            acc = exp(LL_prop-LL_list.back())*cdf(Clust_prop_alpha->get_alpha(),0,sigma_alpha)*
                cdf(Clustering_v->get_alpha(),0,sigma_alpha);
            if (dis_unif(g)<acc)
            {
                Curr_Clust = Clust_prop_alpha;
                LL_list.push_back(LL_prop);
                if (LL_prop>LL_star)
                {
                    Clust_star = std::make_shared<Clustering>(*Curr_Clust);
                    LL_star = LL_prop;
                }
            }else {
                LL_list.push_back(LL_list.back());
            }
        }
    }

    return Clustering_result(Clust_star,LL_star,LL_list);
}