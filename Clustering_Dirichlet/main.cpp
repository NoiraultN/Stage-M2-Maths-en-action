#include <fstream>
#include <vector>
#include <random>
#include <set>
#include "Output_manager.h"
#include "functions.h"


int main(){

    std::string filename = "../../Data/data_clustering_1.ssm";

    VAF_data::SharedPtr data(new VAF_data(filename));

    double a=1, b=1e-3;
    std::random_device rd;
    std::mt19937 gen(rd());;
    double alpha0 = std::uniform_real_distribution<double>(0,10)(gen);

    Clustering::SharedPtr Clustering_v(new Clustering(true,data->get_Nm(),alpha0,0,std::vector<int>(0),
        std::vector<int>(0),std::vector<std::set<int>>()));
    int n_step=1000;
    double sigma_alpha=0.1;

    Clustering_result Result = Sample_cluster(Clustering_v,data,n_step,sigma_alpha,a,b);

    std::string LL_filename = "../../Results/Dirichlet/LL_hist_1.txt";

    OutputManager OutputManager_v;
    OutputManager_v.output_LL(Result.LL_hist,LL_filename);
    OutputManager_v.openOutputFile("../../Results/Dirichlet/Clustering_Dirichlet_1.txt",data->get_Nm());
    OutputManager_v.outputClusters(Result.Clust->get_K(),Result.Clust->get_pi());
    OutputManager_v.closeOutputFile();


    return 0;
}





























