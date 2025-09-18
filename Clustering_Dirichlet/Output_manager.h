#ifndef OUTPUT_MANAGER_H
#define OUTPUT_MANAGER_H

#include <memory>
#include <vector>


class OutputManager {

public:
    typedef std::shared_ptr< OutputManager > SharedPtr;

    OutputManager();
    ~OutputManager();

    void                        openOutputFile(std::string filename, int Nm);
    void                        closeOutputFile();

    void                        outputConsole(std::string s);
    void                        outputClusters(unsigned K, std::vector<int> clusters_pi);

    void                        output_LL(std::vector<double> LL_list, std::string filename);


private:

    std::string                 _outputfile_name;
    std::ofstream               _outputfile;
    int                         _Nm;
    std::string                 _mutations_as_string();
    std::string                 _clusters_as_string(std::vector<int> pi);

};



#endif //OUTPUT_MANAGER_H
