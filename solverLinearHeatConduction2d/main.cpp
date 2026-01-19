// ==================================================
// Preprocessor Variables
// ==================================================
#define VIENNACL_WITH_EIGEN 1  // Enable Interface between Eigen3 and ViennaCL
#define VIENNACL_WITH_OPENMP 1 // Using ViennaCL with OpenMP
#define EIGEN_NO_DEBUG 1       // Disables Eigen3 assertions

// ==================================================
// Includes
// ==================================================
#include <string>          // for string objects
#include <iostream>        // std::cin, std::cout
#include <fstream>         // input output stream to operate on files
#include <array>           // std::array
#include <omp.h>           // open-mp parallel computing

#include <boost/interprocess/managed_shared_memory.hpp> // shared memory

#include "Eigen/Core"   // Eigen Core Module for Eigen::Matrix and Eigen::Array Objects
#include <Eigen/Sparse> // Eigen Sparse Matrix Objects

#include "viennacl/linalg/cg.hpp"             // conjugate cradient solver
#include "viennacl/io/matrix_market.hpp"      // sparse matrix module
#include "viennacl/linalg/jacobi_precond.hpp" // jacobi presonditioner

#include "mesh_module.h"
#include "output_writer_module.h"
#include "2d_elements.h"

// ==================================================
// main Function
// ==================================================

int main(int argc, char *argv[])
{
    std::string projectName      = argv[1];
    std::string workingDirectory = argv[2];
    std::string meshFileName     = argv[3];
    std::string outputName       = projectName + "_output.dat";

    constexpr int numOfVariables = 1;

    // ---- get access to the shared memory established in python ----
    boost::interprocess::managed_shared_memory shm(boost::interprocess::open_only, "linearHeatConduction2dSharedMemory");

    auto sharedMemoryObjectParametersDouble = shm.find<double>("sharedMemoryParametersDouble");
    double* sharedMemoryParametersDouble = sharedMemoryObjectParametersDouble.first;

    const double& timeStepSize        = sharedMemoryParametersDouble[0];
    //const double& timeEnd             = sharedMemoryParametersDouble[1];
    const double& solverTolerance     = sharedMemoryParametersDouble[2];
    const double& massDensity         = sharedMemoryParametersDouble[3];
    const double& specHeatCapacity    = sharedMemoryParametersDouble[4];
    const double& thermalConductivity = sharedMemoryParametersDouble[5];

    auto sharedMemoryObjectParametersInt = shm.find<int>("sharedMemoryParametersInt");
    int* sharedMemoryParametersInt = sharedMemoryObjectParametersInt.first;

    const int& numOfNodes      = sharedMemoryParametersInt[0];
    const int& numOfTimeSteps  = sharedMemoryParametersInt[1];
    const int& numOfBoundaries = sharedMemoryParametersInt[2];
    const int& numOfThreads    = sharedMemoryParametersInt[3];

    auto sharedMemoryObjectInitialConditions = shm.find<double>("sharedMemoryInitialConditions");
    Eigen::Map<Eigen::Array<double, -1, 1>> eigenArrayOutput(sharedMemoryObjectInitialConditions.first, numOfNodes);

    auto sharedMemoryObjectPhysicalTags = shm.find<int>("sharedMemoryPhysicalTags");
    int* arrayPhysicalTags = sharedMemoryObjectPhysicalTags.first;

    auto sharedMemoryObjectBoundaryTypes = shm.find<int>("sharedMemoryBoundaryTypes");
    int* arrayBoundaryTypes = sharedMemoryObjectBoundaryTypes.first;

    auto sharedMemoryObjectBoundaryConditions = shm.find<double>("sharedMemoryBoundaryConditions");
    Eigen::Map<Eigen::Matrix<double, -1, -1>> eigenMatBoundaryLoads(sharedMemoryObjectBoundaryConditions.first, numOfBoundaries*2, numOfTimeSteps);

    auto sharedMemoryObjectFilmCoeff = shm.find<double>("sharedMemoryFilmCoeff");
    double* arrayFilmCoeff = sharedMemoryObjectFilmCoeff.first;

    omp_set_num_threads(numOfThreads); // set the number of threads for multiphreading with open mp

    Mesh mesh(workingDirectory + "/" + meshFileName); // load mesh

    // ---- Identify Dirichlet nodes ----
    Eigen::Array<bool, -1, 1> eigenArrayIsDirichletNode = Eigen::Array<bool, -1, 1>::Zero(numOfNodes);
    Eigen::Array<int, -1, 1> eigenArrayDirichletNodesBoundaryIDs = Eigen::Array<int, -1, 1>::Zero(mesh.boundaryElements.numElements);

    #pragma omp parallel for
    for (int i=0; i<mesh.boundaryElements.numElements; i++)
    {
        for (int j=0; j<numOfBoundaries; j++)
        {
            if ((mesh.boundaryElements.elementTag(i) == arrayPhysicalTags[j]) && (arrayBoundaryTypes[j] == 1))
            {
                eigenArrayIsDirichletNode(mesh.boundaryElements.nodeTag(i,0)) = 1;
                eigenArrayIsDirichletNode(mesh.boundaryElements.nodeTag(i,1)) = 1;
                eigenArrayDirichletNodesBoundaryIDs(mesh.boundaryElements.nodeTag(i,0)) = j;
                eigenArrayDirichletNodesBoundaryIDs(mesh.boundaryElements.nodeTag(i,1)) = j;
                break;
            }
        }
    }

    const int numOfNodesReducedSystem = numOfNodes - eigenArrayIsDirichletNode.sum();

    // ---- Calculate new node indices without Dirichlet nodes ----
    Eigen::Array<int, -1, 1> eigenArrayNewNodeIndices(numOfNodes);

    #pragma omp parallel for
    for (int i=0; i<numOfNodes; i++)
    {
        eigenArrayNewNodeIndices(i) = i;
    }

    for (int i=0; i<mesh.boundaryElements.numElements; i++)
    {
        if (eigenArrayIsDirichletNode(i) == 1)
        {
            eigenArrayNewNodeIndices(Eigen::seq(i+1,numOfNodes)) -=1;
        }
    }

    // ---- Initialise Eigen3 Objects ----
    Eigen::Matrix<double, -1, 1> eigenVecRhsBoundaryConditionPart = Eigen::Matrix<double, -1, 1>::Zero(numOfNodesReducedSystem);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatBoundAlloc(numOfNodesReducedSystem,numOfBoundaries*2);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatBoundAllocTimeIntegPart(numOfNodesReducedSystem,numOfBoundaries*2);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatGlobalSys(numOfNodesReducedSystem,numOfNodesReducedSystem);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatGlobalSysRhsTimeIntegPart(numOfNodesReducedSystem,numOfNodesReducedSystem);

    // ---- Apply initial conditions for solver solution vector ----
    Eigen::Array<double, -1, 1> eigenArrayGlobalSysSol(numOfNodesReducedSystem);

    #pragma omp parallel for
    for (int i=0; i<numOfNodes; i++)
    {
        if (eigenArrayIsDirichletNode(i) != 1)
        {
            eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i)) = eigenArrayOutput(i);
        }
    }

    // ---- Identify elements with Neumann boundary conditions ----
    std::vector<std::array<int, 2>> stdVecBoundaryElementsNeumann;
    for (int i=0; i<mesh.boundaryElements.numElements; i++)
    {
        for (int j=0; j<numOfBoundaries; j++)
        {
            if ((arrayPhysicalTags[j] == mesh.boundaryElements.elementTag(i)) && (arrayBoundaryTypes[j] == 2))
            {
                stdVecBoundaryElementsNeumann.push_back({i,j});
                break;
            }
        }
    }

    // ---- Fill Sparse Matrix ----
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffGlobalSys;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffRhsTimeIntegPart;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAlloc;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocTimeIntegPart;

    using finiteElementsVariants = std::variant<Line2, Triangle3>;

    #pragma omp parallel
    {
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffGlobalSysPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffRhsTimeIntegPartPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate;

        std::array<Eigen::Matrix<double, 2, 1>,8> stdArrayNodes;

        std::array<finiteElementsVariants,2> finiteElementTypes = {Line2{}, Triangle3{}};

        #pragma omp for nowait
        for (std::size_t i = 0; i < stdVecBoundaryElementsNeumann.size(); ++i)
        {
            const std::array<int, 2>& boundaryElement = stdVecBoundaryElementsNeumann[i];

            stdArrayNodes[0] << mesh.nodes.coord(mesh.boundaryElements.nodeTag(boundaryElement[0],0), 0), mesh.nodes.coord(mesh.boundaryElements.nodeTag(boundaryElement[0],0), 1);
            stdArrayNodes[1] << mesh.nodes.coord(mesh.boundaryElements.nodeTag(boundaryElement[0],1), 0), mesh.nodes.coord(mesh.boundaryElements.nodeTag(boundaryElement[0],1), 1);

            std::visit([&](auto& elem)
            {
                elem.setNodes(stdArrayNodes);
                elem.calcLinInteg();
                elem.calcQuadInteg();

                if (eigenArrayIsDirichletNode(mesh.boundaryElements.nodeTag(boundaryElement[0],0)) != 1)
                {
                    // heat flux
                    stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                              2*boundaryElement[1]+1,
                                                                                              elem.eigenVecLinInteg(0)));
                    // convection
                    stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                             eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                             arrayFilmCoeff[boundaryElement[1]]*elem.eigenMatQuadInteg(0,0)));

                    stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                              2*boundaryElement[1],
                                                                                              elem.eigenVecLinInteg(0)*arrayFilmCoeff[boundaryElement[1]]));

                    if (eigenArrayIsDirichletNode(mesh.boundaryElements.nodeTag(boundaryElement[0],1)) != 1)
                    {
                        stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                                 eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                                 arrayFilmCoeff[boundaryElement[1]]*elem.eigenMatQuadInteg(0,1)));
                    }
                    else
                    {
                        stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                                  2*eigenArrayDirichletNodesBoundaryIDs(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                                  -arrayFilmCoeff[boundaryElement[1]]*elem.eigenMatQuadInteg(0,1)));
                    }
                }
                if (eigenArrayIsDirichletNode(mesh.boundaryElements.nodeTag(boundaryElement[0],1)) != 1)
                {
                    stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                              2*boundaryElement[1]+1,
                                                                                              elem.eigenVecLinInteg(1)));

                    // convection
                    stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                             eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                             arrayFilmCoeff[boundaryElement[1]]*elem.eigenMatQuadInteg(1,1)));

                    stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                              2*boundaryElement[1],
                                                                                              elem.eigenVecLinInteg(1)*arrayFilmCoeff[boundaryElement[1]]));

                    if (eigenArrayIsDirichletNode(mesh.boundaryElements.nodeTag(boundaryElement[0],0)) != 1)
                    {
                        stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                                 eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                                 arrayFilmCoeff[boundaryElement[1]]*elem.eigenMatQuadInteg(1,0)));
                    }
                    else
                    {
                        stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.boundaryElements.nodeTag(boundaryElement[0],1)),
                                                                                                  2*eigenArrayDirichletNodesBoundaryIDs(mesh.boundaryElements.nodeTag(boundaryElement[0],0)),
                                                                                                  -arrayFilmCoeff[boundaryElement[1]]*elem.eigenMatQuadInteg(1,0)));
                    }
                }
            }, finiteElementTypes[0]);
        }

        #pragma omp for nowait
        for (int i=0; i<mesh.innerElements.numElements; i++)
        {
            stdArrayNodes[0] << mesh.nodes.coord(mesh.innerElements.nodeTag(i,0),0),  mesh.nodes.coord(mesh.innerElements.nodeTag(i,0),1);
            stdArrayNodes[1] << mesh.nodes.coord(mesh.innerElements.nodeTag(i,1),0),  mesh.nodes.coord(mesh.innerElements.nodeTag(i,1),1);
            stdArrayNodes[2] << mesh.nodes.coord(mesh.innerElements.nodeTag(i,2),0),  mesh.nodes.coord(mesh.innerElements.nodeTag(i,2),1);

            std::visit([&](auto& elem)
            {
                elem.setNodes(stdArrayNodes);
                elem.calcQuadInteg();
                elem.calcQuadIntegGrad();

                elem.eigenMatQuadInteg  *= massDensity*specHeatCapacity/timeStepSize;
                elem.eigenMatQuadIntegGrad *= thermalConductivity;

                for (int j = 0; j<3; j++)
                {
                    if (eigenArrayIsDirichletNode(mesh.innerElements.nodeTag(i,j)) != 1)
                    {
                        for (int k = 0; k<3; k++)
                        {
                            if (eigenArrayIsDirichletNode(mesh.innerElements.nodeTag(i,k)) != 1)
                            {
                                stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.innerElements.nodeTag(i,j)),
                                                                                                         eigenArrayNewNodeIndices(mesh.innerElements.nodeTag(i,k)),
                                                                                                         elem.eigenMatQuadInteg(j,k) + elem.eigenMatQuadIntegGrad(j,k)));

                                stdVecSparseMatCoeffRhsTimeIntegPartPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.innerElements.nodeTag(i,j)),
                                                                                                                eigenArrayNewNodeIndices(mesh.innerElements.nodeTag(i,k)),
                                                                                                                elem.eigenMatQuadInteg(j,k)));
                            }
                            else
                            {
                                stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.innerElements.nodeTag(i,j)),
                                                                                                          2*eigenArrayDirichletNodesBoundaryIDs(mesh.innerElements.nodeTag(i,k)),
                                                                                                          -(elem.eigenMatQuadInteg(j,k) + elem.eigenMatQuadIntegGrad(j,k))));

                                stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate.emplace_back(Eigen::Triplet<double>(eigenArrayNewNodeIndices(mesh.innerElements.nodeTag(i,j)),
                                                                                                                       2*eigenArrayDirichletNodesBoundaryIDs(mesh.innerElements.nodeTag(i,k)),
                                                                                                                       elem.eigenMatQuadInteg(j,k)));
                            }
                        }
                    }
                }
            }, finiteElementTypes[1]);
        }

        #pragma omp critical
        {
            stdVecSparseMatCoeffGlobalSys.insert(stdVecSparseMatCoeffGlobalSys.end(), stdVecSparseMatCoeffGlobalSysPrivate.begin(), stdVecSparseMatCoeffGlobalSysPrivate.end());
            stdVecSparseMatCoeffRhsTimeIntegPart.insert(stdVecSparseMatCoeffRhsTimeIntegPart.end(), stdVecSparseMatCoeffRhsTimeIntegPartPrivate.begin(), stdVecSparseMatCoeffRhsTimeIntegPartPrivate.end());
            stdVecSparseMatCoeffBoundAlloc.insert(stdVecSparseMatCoeffBoundAlloc.end(), stdVecSparseMatCoeffBoundAllocPrivate.begin(), stdVecSparseMatCoeffBoundAllocPrivate.end());
            stdVecSparseMatCoeffBoundAllocTimeIntegPart.insert(stdVecSparseMatCoeffBoundAllocTimeIntegPart.end(), stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate.begin(), stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate.end());
        }
    }
    eigenSparseMatGlobalSys.setFromTriplets(stdVecSparseMatCoeffGlobalSys.begin(), stdVecSparseMatCoeffGlobalSys.end());
    eigenSparseMatGlobalSysRhsTimeIntegPart.setFromTriplets(stdVecSparseMatCoeffRhsTimeIntegPart.begin(), stdVecSparseMatCoeffRhsTimeIntegPart.end());
    eigenSparseMatBoundAlloc.setFromTriplets(stdVecSparseMatCoeffBoundAlloc.begin(), stdVecSparseMatCoeffBoundAlloc.end());
    eigenSparseMatBoundAllocTimeIntegPart.setFromTriplets(stdVecSparseMatCoeffBoundAllocTimeIntegPart.begin(), stdVecSparseMatCoeffBoundAllocTimeIntegPart.end());

    // ---- Initialise viennaCL Objects ----
    viennacl::vector<double> vclVecGlobalSysSol(numOfNodesReducedSystem);
    viennacl::vector<double> vclVecGlobalSysRhsBoundaryPart(numOfNodesReducedSystem);
    viennacl::compressed_matrix<double> vclSparseMatGlobalSys;
    viennacl::compressed_matrix<double> vclSparseMatGlobalSysRhsTimeIntegPart;

    viennacl::copy(eigenSparseMatGlobalSys, vclSparseMatGlobalSys);
    viennacl::copy(eigenSparseMatGlobalSysRhsTimeIntegPart, vclSparseMatGlobalSysRhsTimeIntegPart);
    viennacl::copy(eigenArrayGlobalSysSol,vclVecGlobalSysSol);

    // ---- Setting up Solver ----
    viennacl::linalg::cg_tag solverTagCg(solverTolerance);
    viennacl::linalg::cg_solver<viennacl::vector<double> > vclSolver(solverTagCg);

    // ---- generating output file ----
    OutputFileWriter outputFileWriter(workingDirectory + "/" + outputName);
    outputFileWriter.writeSimulationParameters(numOfVariables,numOfNodes,numOfTimeSteps,timeStepSize);
    outputFileWriter.writeToOutputFile(0,eigenArrayOutput); // write initial conditions to output file

    // ---- time loop ----
    for (int k=1; k<numOfTimeSteps; k++)
    {
        eigenVecRhsBoundaryConditionPart = eigenSparseMatBoundAlloc*eigenMatBoundaryLoads(Eigen::placeholders::all,k) + eigenSparseMatBoundAllocTimeIntegPart*eigenMatBoundaryLoads(Eigen::placeholders::all,k-1);
        viennacl::copy(eigenVecRhsBoundaryConditionPart, vclVecGlobalSysRhsBoundaryPart);

        vclSolver.set_initial_guess(vclVecGlobalSysSol);
        vclVecGlobalSysSol = vclSolver(vclSparseMatGlobalSys,viennacl::linalg::prod(vclSparseMatGlobalSysRhsTimeIntegPart,vclVecGlobalSysSol) + vclVecGlobalSysRhsBoundaryPart);

        viennacl::copy(vclVecGlobalSysSol,eigenArrayGlobalSysSol);

        #pragma omp parallel for
        for (int i=0; i<numOfNodes; i++)
        {
            if (eigenArrayIsDirichletNode(i) != 1)
            {
                eigenArrayOutput(i) = eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i));
            }
            else
            {
                eigenArrayOutput(i) = eigenMatBoundaryLoads(eigenArrayDirichletNodesBoundaryIDs(i),k);
            }
        }
        outputFileWriter.writeToOutputFile(k,eigenArrayOutput);
    }
    outputFileWriter.closeOutputFile();
    return 0;
}
