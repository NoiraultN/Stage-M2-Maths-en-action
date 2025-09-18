#ifndef CLUSTERING_MIXTURE_EM_KMEANS_H
#define CLUSTERING_MIXTURE_EM_KMEANS_H
#include <vector>
#include "VAF_data.h"
#include "lot.h"
#include "Kmeans.h"


class Kmeans {

public:

    typedef std::vector<double> Point;
    typedef std::vector<Point> Point_vect_t;

    Kmeans(VAF_data::SharedPtr data, int n_clusters, Lot::SharedPtr lot);
    void compute_clusters(int n_it);
    std::vector<int> get_clusters();
    Point_vect_t get_points();
    std::vector<std::vector<double>> get_centroids_T();

private:

    Point_vect_t _points;
    Point_vect_t _centroids;
    int _n_clusters;
    std::vector<int> _pi;
    int _Nm;
    int _Ns;
    Lot::SharedPtr _lot;

    void _data_to_points(VAF_data::SharedPtr data);
    void _initialize_centroids();
    void _initialize_Kmeanspp();
    double _squared_distance(Point a, Point b);
    void _update_pi();
    void _update_centroids();

};


#endif //CLUSTERING_MIXTURE_EM_KMEANS_H