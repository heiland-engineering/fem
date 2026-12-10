#include "elements3d.h"

int main(int argc, char *argv[])
{
    const std::string_view outputName       = argv[1];
    const std::string_view workingDirectory = argv[2];
    const std::string_view meshFileName     = argv[3];

    const std::filesystem::path basePath   = workingDirectory;
    const std::filesystem::path meshPath   = basePath / meshFileName; 
    const std::filesystem::path outputPath = basePath / outputName;

    constexpr int numOfVariables = 1;

    // ---- get access to the shared memory established in python ----
    boost::interprocess::managed_shared_memory shm(boost::interprocess::open_only, "linearHeatConduction2dSharedMemory");

    const auto [sharedParamsDoublePtr, sharedParamsDoubleCount] = shm.find<double>("sharedMemoryParametersDouble");
    const auto [sharedParamsIntPtr,    sharedParamsIntCount]    = shm.find<int>   ("sharedMemoryParametersInt");
    const auto [initialConditionsPtr,  initialConditionsCount]  = shm.find<double>("sharedMemoryInitialConditions");
    const auto [physicalTagsPtr,       physicalTagsCount]       = shm.find<int>   ("sharedMemoryPhysicalTags");
    const auto [boundaryTypesPtr,      boundaryTypesCount]      = shm.find<int>   ("sharedMemoryBoundaryTypes");
    const auto [boundaryConditionsPtr, boundaryConditionsCount] = shm.find<double>("sharedMemoryBoundaryConditions");
    const auto [filmCoeffPtr, filmCoeffCount]                   = shm.find<double>("sharedMemoryFilmCoeff");

    const std::span<const double> paramsDouble {sharedParamsDoublePtr, sharedParamsDoubleCount};
    const std::span<const int>    paramsInt    {sharedParamsIntPtr,    sharedParamsIntCount};
    const std::span<const int>    arrayPhysicalTags  {physicalTagsPtr,  physicalTagsCount};
    const std::span<const int>    arrayBoundaryTypes {boundaryTypesPtr, boundaryTypesCount};
    const std::span<const double> arrayFilmCoeff {filmCoeffPtr, filmCoeffCount};

    const double& frequency           = paramsDouble[0];
    const double& solverTolerance     = paramsDouble[1];
    const double& massDensity         = paramsDouble[2];
    const double& specHeatCapacity    = paramsDouble[3];
    const double& thermalConductivity = paramsDouble[4];

    const int& numOfNodes      = paramsInt[0];
    const int& numOfTimeSteps  = paramsInt[1];
    const int& numOfBoundaries = paramsInt[2];
    const int& numOfThreads    = paramsInt[3];

    Eigen::Map<Eigen::Array<double, -1, 1>>   eigenArrayOutput(initialConditionsPtr, numOfNodes);
    Eigen::Map<Eigen::Matrix<double, -1, -1>> eigenMatBoundaryLoads(boundaryConditionsPtr, numOfBoundaries*2, numOfTimeSteps);

    omp_set_num_threads(numOfThreads); // set the number of threads for multiphreading with open mp

    Mesh mesh(meshPath.string()); // load mesh

    // ---- Identify Dirichlet nodes  and Neumann nodes ----
    Eigen::Array<int, -1, 2> eigenArrayDirichletNodes = getDirichletNodes(mesh, arrayPhysicalTags, arrayBoundaryTypes);
    std::vector<std::array<int, 2>> stdVecBoundaryElementsNeumann = getBoundaryElementsNeumann(mesh, arrayPhysicalTags, arrayBoundaryTypes);

    const int numOfNodesReducedSystem = numOfNodes - eigenArrayDirichletNodes.col(0).sum();

    // ---- Calculate new node indices without Dirichlet nodes ----
    Eigen::Array<int, -1, 1> eigenArrayNewNodeIndices = calcNewNodeIndices(mesh, eigenArrayDirichletNodes);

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
        if (eigenArrayDirichletNodes(i,0) != 1)
        {
            eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i)) = eigenArrayOutput(i);
        }
    }

    // ---- Fill Sparse Matrix ----
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffGlobalSys;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffRhsTimeIntegPart;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAlloc;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocTimeIntegPart;

    using supportedElements = std::variant<Line2, Triangle3, Quadrangle4, Tetrahedron4, Hexahedron8>;

    #pragma omp parallel
    {
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffGlobalSysPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffRhsTimeIntegPartPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate;

        std::array<Eigen::Matrix<double, 3, 1>,8> stdArrayNodes;

        std::array<supportedElements,5> finiteElementTypes = {Line2{}, Triangle3{}, Quadrangle4{}, Tetrahedron4{}, Hexahedron8{}};

        #pragma omp for nowait
        for (std::size_t i = 0; i < stdVecBoundaryElementsNeumann.size(); ++i)
        {
            const int& elementId  = stdVecBoundaryElementsNeumann[i][0];
            const int& boundaryId = stdVecBoundaryElementsNeumann[i][1];
            const auto& elemMeta  = mesh.elements[elementId]; 

            for (int j = 0; j<elemMeta.nodeSetCount; j++)
            {
                stdArrayNodes[j] << mesh.nodeCoordinates[elemMeta.nodeSet[j]][0],
                                    mesh.nodeCoordinates[elemMeta.nodeSet[j]][1],
                                    mesh.nodeCoordinates[elemMeta.nodeSet[j]][2];
            }

            std::visit([&](auto& elem)
            {
                elem.setNodes(stdArrayNodes);
                elem.calcShapeInteg();
                elem.calcShapeShapeInteg();

                for (int j = 0; j<elemMeta.nodeSetCount; j++)
                {
                    if (eigenArrayDirichletNodes(elemMeta.nodeSet[j],0) != 1)
                    {
                        // right hand side part of Robin boundary condition
                        stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(
                            eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                            2*boundaryId,
                            elem.shapeInteg(j)*arrayFilmCoeff[boundaryId]));

                        // right hand side Neumann load vector
                        stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(
                            eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                            2*boundaryId+1,
                            elem.shapeInteg(j)));
                                
                        for (int k = 0; k<elemMeta.nodeSetCount; k++)
                        {
                            if (eigenArrayDirichletNodes(elemMeta.nodeSet[k],0) != 1)
                            {
                                // left hand side part of Robin boundary condition
                                stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[k]),
                                    arrayFilmCoeff[boundaryId]*elem.shapeShapeInteg(j,k)));
                            }
                            else
                            {   // right hand side part of Dirichlet boundary conditions
                                stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                                    2*eigenArrayDirichletNodes(elemMeta.nodeSet[k],1),
                                    -arrayFilmCoeff[boundaryId]*elem.shapeShapeInteg(j,k)));
                            }
                        }
                    }
                }
            }, finiteElementTypes[elemMeta.type]);
        }

        #pragma omp for nowait
        for (int i=mesh.numOfBoundaryElements; i<mesh.numOfElements; i++)
        {
            const auto& elemMeta = mesh.elements[i];   

            for (int j = 0; j<elemMeta.nodeSetCount; j++)
            {
                stdArrayNodes[j] << mesh.nodeCoordinates[elemMeta.nodeSet[j]][0],
                                    mesh.nodeCoordinates[elemMeta.nodeSet[j]][1],
                                    mesh.nodeCoordinates[elemMeta.nodeSet[j]][2];
            }

            std::visit([&](auto& elem)
            {
                elem.setNodes(stdArrayNodes);
                elem.calcShapeShapeInteg();
                elem.calcGradGradIntegLaplace();

                elem.shapeShapeInteg  *= massDensity*specHeatCapacity*frequency;
                elem.gradGradIntegLaplace *= thermalConductivity;

                for (int j = 0; j<elemMeta.nodeSetCount; j++)
                {
                    if (eigenArrayDirichletNodes(elemMeta.nodeSet[j],0) != 1)
                    {
                        for (int k = 0; k<elemMeta.nodeSetCount; k++)
                        {
                            if (eigenArrayDirichletNodes(elemMeta.nodeSet[k],0) != 1)
                            {
                                stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[k]),
                                    elem.shapeShapeInteg(j,k) + elem.gradGradIntegLaplace(j,k)));

                                stdVecSparseMatCoeffRhsTimeIntegPartPrivate.emplace_back(Eigen::Triplet<double>(
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[k]),
                                    elem.shapeShapeInteg(j,k)));
                            }
                            else
                            {
                                stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                                    2*eigenArrayDirichletNodes(elemMeta.nodeSet[k],1),
                                    -(elem.shapeShapeInteg(j,k) + elem.gradGradIntegLaplace(j,k))));

                                stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate.emplace_back(Eigen::Triplet<double>(
                                    eigenArrayNewNodeIndices(elemMeta.nodeSet[j]),
                                    2*eigenArrayDirichletNodes(elemMeta.nodeSet[k],1),
                                    elem.shapeShapeInteg(j,k)));
                            }
                        }
                    }
                }
            }, finiteElementTypes[elemMeta.type]);
        }

        #pragma omp critical
        {
            mergeVec(stdVecSparseMatCoeffGlobalSys, stdVecSparseMatCoeffGlobalSysPrivate);
            mergeVec(stdVecSparseMatCoeffBoundAlloc, stdVecSparseMatCoeffBoundAllocPrivate);
            mergeVec(stdVecSparseMatCoeffRhsTimeIntegPart, stdVecSparseMatCoeffRhsTimeIntegPartPrivate);
            mergeVec(stdVecSparseMatCoeffBoundAllocTimeIntegPart,stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate);
        }
    }
    eigenSparseMatGlobalSys.setFromTriplets(
        stdVecSparseMatCoeffGlobalSys.begin(), 
        stdVecSparseMatCoeffGlobalSys.end());

    eigenSparseMatGlobalSysRhsTimeIntegPart.setFromTriplets(
        stdVecSparseMatCoeffRhsTimeIntegPart.begin(), 
        stdVecSparseMatCoeffRhsTimeIntegPart.end());

    eigenSparseMatBoundAlloc.setFromTriplets(
        stdVecSparseMatCoeffBoundAlloc.begin(), 
        stdVecSparseMatCoeffBoundAlloc.end());

    eigenSparseMatBoundAllocTimeIntegPart.setFromTriplets(
        stdVecSparseMatCoeffBoundAllocTimeIntegPart.begin(), 
        stdVecSparseMatCoeffBoundAllocTimeIntegPart.end());

    // ---- Initialise viennaCL Objects ----
    viennacl::vector<double> vclVecGlobalSysSol = copyFromEigen(eigenArrayGlobalSysSol);
    viennacl::vector<double> vclVecGlobalSysRhsBoundaryPart(numOfNodesReducedSystem);
    viennacl::compressed_matrix<double> vclSparseMatGlobalSys = copyFromEigen(eigenSparseMatGlobalSys);
    viennacl::compressed_matrix<double> vclSparseMatGlobalSysRhsTimeIntegPart = copyFromEigen(eigenSparseMatGlobalSysRhsTimeIntegPart);

    // ---- Setting up Solver ----
    viennacl::linalg::cg_tag solverTagCg(solverTolerance);
    viennacl::linalg::cg_solver<viennacl::vector<double> > vclSolver(solverTagCg);
    viennacl::linalg::jacobi_precond<viennacl::compressed_matrix<double> > precond(vclSparseMatGlobalSys, viennacl::linalg::jacobi_tag());

    // ---- generating output file ----
    OutputFileWriter outputFileWriter(outputPath.string());
    outputFileWriter.writeSimulationParameters(numOfVariables,numOfNodes,numOfTimeSteps,frequency);
    outputFileWriter.writeToOutputFile(0,eigenArrayOutput); // write initial conditions to output file

    // ---- time loop ----
    for (int k=1; k<numOfTimeSteps; k++)
    {
        eigenVecRhsBoundaryConditionPart = eigenSparseMatBoundAlloc*eigenMatBoundaryLoads(Eigen::placeholders::all,k) + eigenSparseMatBoundAllocTimeIntegPart*eigenMatBoundaryLoads(Eigen::placeholders::all,k-1);
        viennacl::copy(eigenVecRhsBoundaryConditionPart, vclVecGlobalSysRhsBoundaryPart);

        vclSolver.set_initial_guess(vclVecGlobalSysSol);
        vclVecGlobalSysSol = vclSolver(vclSparseMatGlobalSys,viennacl::linalg::prod(vclSparseMatGlobalSysRhsTimeIntegPart,vclVecGlobalSysSol) + vclVecGlobalSysRhsBoundaryPart,precond);

        viennacl::copy(vclVecGlobalSysSol,eigenArrayGlobalSysSol);

        #pragma omp parallel for
        for (int i=0; i<numOfNodes; i++)
        {
            if (eigenArrayDirichletNodes(i,0) != 1)
            {
                eigenArrayOutput(i) = eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i));
            }
            else
            {
                eigenArrayOutput(i) = eigenMatBoundaryLoads(2*eigenArrayDirichletNodes(i,1),k);
            }
        }
        outputFileWriter.writeToOutputFile(k,eigenArrayOutput);
    }
    outputFileWriter.closeOutputFile();
    return 0;
}
