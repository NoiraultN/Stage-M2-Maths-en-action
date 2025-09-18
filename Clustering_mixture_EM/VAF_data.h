#ifndef VAF_DATA_H
#define VAF_DATA_H
#include <fstream>
#include <memory>
#include <string>
#include <vector>


class VAF_data {

public:

    //axis1: mutation, axis2: sample
    typedef std::vector<std::vector<int>>   VAF_table_t;
    typedef std::shared_ptr<VAF_data>       SharedPtr;

    VAF_data(VAF_table_t V, VAF_table_t R);
    VAF_data(std::string filename);
    ~VAF_data();
    VAF_table_t                             get_V(){return _V;};
    VAF_table_t                             get_R(){return _R;};
    int                                     get_Ns() const {return _Ns;};
    int                                     get_Nm() const {return _Nm;};
    void                                    set_V(VAF_table_t V);
    void                                    set_R(VAF_table_t R);


private:

    std::vector<std::string>                split(std::string s, const std::string &delimiter);

    void                                    assign_VR();
    VAF_table_t                             _V;
    VAF_table_t                             _R;
    std::string                             _filename;
    std::ifstream                           _datafile;
    int                                     _Nm;
    int                                     _Ns;

};



#endif //VAF_DATA_H
