#include <string>          // for string objects
#include <iostream>        // std::cin, std::cout
#include <fstream>         // input output stream to operate on files
#include <array>           // std::array
#include <omp.h>           // open-mp parallel computing
#include <span>
#include <filesystem>

#include <boost/interprocess/managed_shared_memory.hpp> // shared memory

#include "Eigen/Core"   // Eigen Core Module for Eigen::Matrix and Eigen::Array Objects
#include <Eigen/Sparse> // Eigen Sparse Matrix Objects

#include "viennacl/linalg/cg.hpp"             // conjugate cradient solver
#include "viennacl/io/matrix_market.hpp"      // sparse matrix module
#include "viennacl/linalg/jacobi_precond.hpp" // jacobi presonditioner

#include "mesh_module.h"
#include "output_writer_module.h"
#include "solver_helpers.h"