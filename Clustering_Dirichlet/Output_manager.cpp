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
    _outputfile << boost::str(boost::format("%s\t%s") % "K" % _mutations_as_string()) << std::endl;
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

void OutputManager::outputClusters(unsigned K, std::vector<int> clusters_pi) {
    assert(_outputfile.is_open());
    _outputfile << boost::str(boost::format("%d\t%s") % K % _clusters_as_string(clusters_pi)) << std::endl;
}

void OutputManager::output_LL(std::vector<double> LL_list, std::string filename) {
    std::ofstream txt_output;
    txt_output.open (filename);
    for (double element : LL_list)
        txt_output << element << "\n";
    txt_output.close();
}

