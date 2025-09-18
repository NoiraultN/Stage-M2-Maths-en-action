cmake_minimum_required(VERSION 3.31)
project(Clustering_mixture_EM)

set(CMAKE_CXX_STANDARD 20)

add_executable(Clustering_mixture
        main.cpp
        EM.cpp
        lot.cpp
        VAF_data.cpp
        Output_manager.cpp
        functions.cpp
        Mixture_generation.cpp
        Kmeans.cpp
)
