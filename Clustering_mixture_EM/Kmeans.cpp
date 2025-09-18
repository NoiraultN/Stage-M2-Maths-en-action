#include "Kmeans.h"

#include <set>

Kmeans::Kmeans(VAF_data::SharedPtr data, int n_clusters, Lot::SharedPtr lot) {
    _lot = lot;
    _data_to_points(data);
    _Nm = _points.size();
    _Ns = _points[0].size();
    _n_clusters = n_clusters;
    _pi = std::vector<int>(_Nm,-1);
    _centroids = Point_vect_t(_n_clusters,Point(_Ns,0));
}


void Kmeans::_data_to_points(VAF_data::SharedPtr data) {
    std::vector<std::vector<int>> V,R;
    V = data->get_V();
    R = data->get_R();

    _points = Point_vect_t(V.size(),Point(V[0].size(),0));

    for (int i=0;i<V.size();i++) {
        for (int s=0;s<V[0].size();s++) {
            _points[i][s] = double(V[i][s])/(V[i][s]+R[i][s]);
        }
    }
}


std::vector<int> Kmeans::get_clusters() {
    return _pi;
}


Kmeans::Point_vect_t Kmeans::get_points() {
    return _points;
}


std::vector<std::vector<double> > Kmeans::get_centroids_T() {
    std::vector<std::vector<double>> phi(_Ns,std::vector<double>(_n_clusters));
    for (int s=0;s<_Ns;s++) {
        for (int k=0;k<_n_clusters;k++) {
            phi[s][k] = _centroids[k][s];
        }
    }
    return phi;
}


void Kmeans::_initialize_centroids() {
    std::set<int> chosen_points{};
    int curr_point;

    while (chosen_points.size()!=_n_clusters) {
        curr_point = _lot->randint(0,_Nm-1);
        if (!chosen_points.contains(curr_point)) {
            _centroids[chosen_points.size()] = _points[curr_point];
            chosen_points.insert(curr_point);
        }
    }
}


void Kmeans::_initialize_Kmeanspp() {

    std::vector<double> proba_point(_Nm,0);

    _centroids[0] = _points[_lot->randint(0,_Nm-1)];

    for (int k=1;k<_n_clusters;k++) {
        for (int i=0;i<_Nm;i++) {
            proba_point[i] = std::numeric_limits<double>::max();
            for (auto c_point : _centroids) {
                proba_point[i] = std::min(proba_point[i],_squared_distance(_points[i],c_point));
            }
        }
        _centroids[k] = _points[_lot->discrete(proba_point)];
    }
}


double Kmeans::_squared_distance(Point a, Point b) {
    assert(a.size()==b.size());
    double dist = 0;
    for (int i=0;i<a.size();i++) {
        dist += pow(a[i]-b[i],2);
    }
    return dist;
}


void Kmeans::_update_pi() {

    for (int i=0;i<_Nm;i++) {
        double min_dist =std::numeric_limits<double>::max();
        for (int k=0;k<_n_clusters;k++) {
            double dist_k = _squared_distance(_points[i],_centroids[k]);
            if (dist_k<min_dist) {
                min_dist = dist_k;
                _pi[i] = k;
            }
        }
    }
}


void Kmeans::_update_centroids() {

    std::vector<int> n_point_clust(_n_clusters,0);
    Point_vect_t sum_coord(_n_clusters,Point(_Ns,0));

    for (int i=0;i<_Nm;i++) {
        n_point_clust[_pi[i]]++;
        for (int s=0;s<_Ns;s++) {
            sum_coord[_pi[i]][s] += _points[i][s];
        }
    }

    for (int k=0;k<_n_clusters;k++) {
        for (int s=0;s<_Ns;s++) {
            _centroids[k][s] = sum_coord[k][s]/n_point_clust[k];
        }
    }
}


void Kmeans::compute_clusters(int n_it) {

    _initialize_Kmeanspp();

    auto prev_pi = _pi;
    _update_pi();

    for (int it=0;it<n_it and _pi!=prev_pi;it++) {
        prev_pi = _pi;
        _update_centroids();
        _update_pi();
    }

}



