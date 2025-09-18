//
// Created by noirault on 16/07/25.
//

#ifndef OUTPUT_MANAGER_H
#define OUTPUT_MANAGER_H

#include <memory>
#include "VAF_data.h"


class OutputManager {

public:
    typedef std::shared_ptr< OutputManager > SharedPtr;

    OutputManager();
    ~OutputManager();

    void                        openOutputFile(std::string filename, int Nm);
    void                        closeOutputFile();

    void                        outputConsole(std::string s);
    void                        outputClusters(unsigned K, double lnL, double AIC, std::vector<int> clusters_pi);

    void                        writeSSM(std::string filename, VAF_data::VAF_table_t V, VAF_data::VAF_table_t R);


private:

    std::string                 _outputfile_name;
    std::ofstream               _outputfile;
    int                         _Nm;
    std::string                 _mutations_as_string();
    std::string                 _clusters_as_string(std::vector<int> pi);

};



#endif //OUTPUT_MANAGER_H
