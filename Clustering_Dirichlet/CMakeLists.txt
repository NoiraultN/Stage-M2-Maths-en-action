cmake_minimum_required(VERSION 4.0)
project(Clustering_Dirichlet)

set(CMAKE_CXX_STANDARD 20)

add_executable(Clustering_Dirichlet
        main.cpp
        clustering.cpp
        Output_manager.cpp
        functions.cpp
        VAF_data.cpp)
