#include "VAF_data.h"

#include <fstream>
#include <utility>
#include <vector>
#include <iostream>


VAF_data::VAF_data(VAF_table_t V, VAF_table_t R) {
    _V = V;
    _R = R;
    _Nm = _V.size();
    _Ns = _V[0].size();
    _filename = "";
}


VAF_data::VAF_data(std::string filename)
{
    _filename = filename;
    _Nm = 0;
    _Ns = 0;
    _datafile.open(_filename);
    assign_VR();
}


VAF_data::~VAF_data()
{
    if (_datafile.is_open())
    {
        _datafile.close();
    }
}


void VAF_data::set_V(VAF_table_t V)
{
    _V = std::move(V);
    _Ns = _V.size();
}


void VAF_data::set_R(VAF_table_t R)
{
    _R = R;
}


std::vector<std::string> VAF_data::split(std::string s, const std::string& delimiter) {
    std::vector<std::string> tokens;
    size_t pos = 0;
    std::string token;
    while ((pos = s.find(delimiter)) != std::string::npos) {
        token = s.substr(0, pos);
        tokens.push_back(token);
        s.erase(0, pos + delimiter.length());
    }
    tokens.push_back(s);

    return tokens;
}

void VAF_data::assign_VR()
{
    int S_max=1000;
    if (_datafile.is_open())
    {
        std::string myText;
        getline(_datafile, myText);
        while ( getline (_datafile,myText) )
        {
            std::vector<std::string> sep_line = split(myText, "\t");
            std::vector<std::string> Vmut_str = split(sep_line[2], ",");
            std::vector<std::string> VpRmut_str = split(sep_line[3], ",");
            std::vector<int> Vmut;
            std::vector<int> Rmut;
            for (int s=0; s<Vmut_str.size() and s<S_max;s++)
            {
                int Vmut_s = std::stoi(Vmut_str[s]);
                int VpRmut_s = std::stoi(VpRmut_str[s]);
                Vmut.push_back(Vmut_s);
                Rmut.push_back(VpRmut_s-Vmut_s);
            }
            _V.push_back(Vmut);
            _R.push_back(Rmut);
        }
        _datafile.close();
    }

    else std::cout << "Unable to open file";

    _Nm = _V.size();
    _Ns = _V[0].size();
}
