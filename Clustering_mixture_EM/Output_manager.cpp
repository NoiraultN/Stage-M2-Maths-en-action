#include <cassert>
#include <fstream>
#include "Output_manager.h"
#include <iostream>
#include <boost/format.hpp>


OutputManager::OutputManager() {
    _outputfile_name = "clusters.dat";
}

OutputManager::~OutputManager() {
}

void OutputManager::openOutputFile(std::string filename, int Nm) {
    assert(!_outputfile.is_open());
    _Nm = Nm;
    _outputfile_name = filename;
    _outputfile.open(_outputfile_name.c_str());
    if (!_outputfile.is_open())
        std::cout << boost::str(boost::format("Could not open parameter file \"%s\"") % _outputfile_name);
    _outputfile << boost::str(boost::format("%s\t%s\t%s\t%s") % "K" % "lnL" % "AIC" % _mutations_as_string()) << std::endl;
}

void OutputManager::closeOutputFile() {
    assert(_outputfile.is_open());
    _outputfile.close();
}

void OutputManager::outputConsole(std::string s) {
    std::cout << s << std::endl;
}

std::string OutputManager::_mutations_as_string() {
    std::string mut_string{};
    for (int i=0;i<_Nm;i++) {
        mut_string += "mut_" + std::to_string(i) + "\t";
    }
    return mut_string;
}

std::string OutputManager::_clusters_as_string(std::vector<int> pi) {
    std::string clust_string{};
    for (int i=0;i<_Nm;i++) {
        clust_string += std::to_string(pi[i]) + "\t";
    }
    return clust_string;
}

void OutputManager::outputClusters(unsigned K, double lnL, double AIC, std::vector<int> clusters_pi) {
    assert(_outputfile.is_open());
    _outputfile << boost::str(boost::format("%d\t%.5f\t%.5f\t%s") % K % lnL % AIC % _clusters_as_string(clusters_pi)) << std::endl;
}

void OutputManager::writeSSM(std::string filename, VAF_data::VAF_table_t V, VAF_data::VAF_table_t R) {
    std::ofstream file(filename);
    assert(file.is_open());
    int n_mut = V.size();
    int n_sample = V[0].size();
    file << "id\tname\tvar_reads\ttotal_reads\tvar_read_prob" << std::endl;
    for (int i_mut=0;i_mut<n_mut;i_mut++) {

        file << "s" << i_mut << "\tmut" << i_mut << "\t";

        for (int i_sample=0;i_sample<n_sample-1;i_sample++) {
            file << V[i_mut][i_sample] << ",";
        }
        file << V[i_mut][n_sample-1] << "\t";

        for (int i_sample=0;i_sample<n_sample-1;i_sample++) {
            file << V[i_mut][i_sample] + R[i_mut][i_sample] << ",";
        }
        file << V[i_mut][n_sample-1] + R[i_mut][n_sample-1] << "\t";

        for (int i_sample=0;i_sample<n_sample-1;i_sample++) {
            file << "0.5" << ",";
        }
        file << "0.5" << std::endl;
    }
    file.close();
}

