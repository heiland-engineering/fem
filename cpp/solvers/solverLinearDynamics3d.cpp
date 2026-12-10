#include "elements3d.h"

int main(int argc, char *argv[])
{
    const std::string_view outputName       = argv[1];
    const std::string_view workingDirectory = argv[2];
    const std::string_view meshFileName     = argv[3];

    const std::filesystem::path basePath   = workingDirectory;
    const std::filesystem::path meshPath   = basePath / meshFileName; 
    const std::filesystem::path outputPath = basePath / outputName;

    constexpr int numOfVariables = 10;

    // ---- get access to the shared memory established in python ----
    boost::interprocess::managed_shared_memory shm(boost::interprocess::open_only, "linearDynamicsSharedMemory");

    const auto [sharedParamsDoublePtr, sharedParamsDoubleCount] = shm.find<double>("sharedMemoryParametersDouble");
    const auto [sharedParamsIntPtr,    sharedParamsIntCount]    = shm.find<int>   ("sharedMemoryParametersInt");
    const auto [initialConditionsPtr,  initialConditionsCount]  = shm.find<double>("sharedMemoryInitialConditions");
    const auto [physicalTagsPtr,       physicalTagsCount]       = shm.find<int>   ("sharedMemoryPhysicalTags");
    const auto [boundaryTypesPtr,      boundaryTypesCount]      = shm.find<int>   ("sharedMemoryBoundaryTypes");
    const auto [boundaryConditionsPtr, boundaryConditionsCount] = shm.find<double>("sharedMemoryBoundaryConditions");

    const std::span<const double> paramsDouble {sharedParamsDoublePtr, sharedParamsDoubleCount};
    const std::span<const int>    paramsInt    {sharedParamsIntPtr,    sharedParamsIntCount};
    const std::span<const int>    arrayPhysicalTags  {physicalTagsPtr,  physicalTagsCount};
    const std::span<const int>    arrayBoundaryTypes {boundaryTypesPtr, boundaryTypesCount};

    const double& frequency       = paramsDouble[0];
    const double& solverTolerance = paramsDouble[1];
    const double& massDensity     = paramsDouble[2];
    const double& elasticModulus  = paramsDouble[3];
    const double& poissonRatio    = paramsDouble[4];

    const int& numOfNodes      = paramsInt[0];
    const int& numOfTimeSteps  = paramsInt[1];
    const int& numOfBoundaries = paramsInt[2];
    const int& numOfThreads    = paramsInt[3];

    const double lame1 = poissonRatio * elasticModulus / ((1.0 - 2.0*poissonRatio) * (1.0 + poissonRatio));
    const double lame2 = 0.5 * elasticModulus / (1.0 + poissonRatio);

    Eigen::Array<double, -1, 1> eigenArrayOutput = Eigen::Array<double, -1, 1>::Zero(numOfNodes*numOfVariables);
    eigenArrayOutput.head(numOfNodes * 3) = Eigen::Map<Eigen::Array<double, Eigen::Dynamic, 1>>(initialConditionsPtr, numOfNodes * 3);

    Eigen::Map<Eigen::Matrix<double, -1, -1>> eigenMatBoundaryLoads(boundaryConditionsPtr, numOfBoundaries*3, numOfTimeSteps);

    omp_set_num_threads(numOfThreads); // set the number of threads for multiphreading with open mp

    Mesh mesh(meshPath.string()); // load mesh

    // ---- Identify Dirichlet nodes  and Neumann nodes ----
    Eigen::Array<int, -1, 2> eigenArrayDirichletNodes = getDirichletNodes(mesh, arrayPhysicalTags, arrayBoundaryTypes);
    std::vector<std::array<int, 2>> stdVecBoundaryElementsNeumann = getBoundaryElementsNeumann(mesh, arrayPhysicalTags, arrayBoundaryTypes);

    const int numOfNodesReducedSystem = numOfNodes - eigenArrayDirichletNodes.col(0).sum();

    // ---- Calculate new node indices without Dirichlet nodes ----
    Eigen::Array<int, -1, 1> eigenArrayNewNodeIndices = calcNewNodeIndices(mesh, eigenArrayDirichletNodes);

    // ---- Initialise Eigen3 Objects ----
    Eigen::Matrix<double, -1, 1> eigenVecRhsBoundaryConditionPart = Eigen::Matrix<double, -1, 1>::Zero(numOfNodesReducedSystem*3);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatBoundAlloc(numOfNodesReducedSystem*3,numOfBoundaries*3);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatBoundAllocTimeIntegPart(numOfNodesReducedSystem*3,numOfBoundaries*3);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatGlobalSys(numOfNodesReducedSystem*3,numOfNodesReducedSystem*3);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatGlobalSysRhsTimeIntegPart(numOfNodesReducedSystem*3,numOfNodesReducedSystem*3);
    Eigen::SparseMatrix<double, Eigen::RowMajor> eigenSparseMatStresses(6*numOfNodes,3*numOfNodes);
    Eigen::Array<double, -1, 1> eigenArrayDisplacement(3*numOfNodes);
    Eigen::Array<double, -1, 1> eigenArrayStresses(6*numOfNodes); 

    // ---- Apply initial conditions for solver solution vector ----
    Eigen::Array<double, -1, 1> eigenArrayGlobalSysSol(numOfNodesReducedSystem*3);
    #pragma omp parallel for
    for (int i=0; i<numOfNodes; i++)
    {
        if (eigenArrayDirichletNodes(i,0) != 1)
        {
            eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i))                              = eigenArrayOutput(i);
            eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i)+numOfNodesReducedSystem)      = eigenArrayOutput(i+numOfNodes);
            eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i)+ 2 * numOfNodesReducedSystem) = eigenArrayOutput(i+ 2 * numOfNodes);
        }
    }

    // ---- Transfer Node coordinates to output array
    #pragma omp parallel for
    for (int i=0; i<numOfNodes; i++)
    {
        eigenArrayOutput(i)                = mesh.nodeCoordinates[i][0];
        eigenArrayOutput(i+numOfNodes)     = mesh.nodeCoordinates[i][1];
        eigenArrayOutput(i+ 2* numOfNodes) = mesh.nodeCoordinates[i][2];
    }

    // ---- calculate nodal weight for stress calculation
    Eigen::Array<double, -1, 1> eigenArrayNodalWeights = calcNodalWeights(mesh);

    // ---- Fill Sparse Matrix ----
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffGlobalSys;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffRhsTimeIntegPart;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAlloc;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocTimeIntegPart;
    std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffStresses;

    using supportedElements = std::variant<Line2, Triangle3, Quadrangle4, Tetrahedron4, Hexahedron8>;

    #pragma omp parallel
    {
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffGlobalSysPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffRhsTimeIntegPartPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate;
        std::vector<Eigen::Triplet<double>> stdVecSparseMatCoeffStressesPrivate;

        std::array<Eigen::Matrix<double, 3, 1>,8> stdArrayNodes;

        std::array<supportedElements,5> finiteElementTypes = {Line2{}, Triangle3{}, Quadrangle4{}, Tetrahedron4{}, Hexahedron8{}};

        #pragma omp for nowait
        for (std::size_t i = 0; i < stdVecBoundaryElementsNeumann.size(); ++i)
        {
            const int& elementId   = stdVecBoundaryElementsNeumann[i][0];
            const int& boundaryId  = stdVecBoundaryElementsNeumann[i][1];
            const auto& elemMeta   = mesh.elements[elementId]; 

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

                for (int j = 0; j< elemMeta.nodeSetCount; j++)
                {
                    if (eigenArrayDirichletNodes(elemMeta.nodeSet[j],0) != 1)
                    {
                        for (int k = 0; k<3; k++)
                        {
                            stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(
                                eigenArrayNewNodeIndices(elemMeta.nodeSet[j])+k*numOfNodesReducedSystem,
                                boundaryId+k*numOfBoundaries,
                                elem.shapeInteg(j)));
                        }
                    }
                }
            }, finiteElementTypes[elemMeta.type]);
        }

        Eigen::Matrix<double, -1, -1> eigenMatMass;
        Eigen::Matrix<double, -1, -1> eigenMatStiffness;

        #pragma omp for nowait
        for (int i=mesh.numOfBoundaryElements; i<mesh.numOfElements; i++)
        {
            const auto& elemMeta = mesh.elements[i];   
            const int n = elemMeta.nodeSetCount;

            for (int j = 0; j<n; j++)
            {
                stdArrayNodes[j] << mesh.nodeCoordinates[elemMeta.nodeSet[j]][0], 
                                    mesh.nodeCoordinates[elemMeta.nodeSet[j]][1],
                                    mesh.nodeCoordinates[elemMeta.nodeSet[j]][2];
            }

            std::visit([&](auto& elem)
            {
                elem.setNodes(stdArrayNodes);
                
                eigenMatMass      = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>::Zero(3*n, 3*n);
                eigenMatStiffness = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>::Zero(3*n, 3*n);

                elem.calcShapeShapeInteg();
                eigenMatMass(Eigen::seqN(0,n),Eigen::seqN(0,n))     = elem.shapeShapeInteg*frequency*frequency*massDensity;
                eigenMatMass(Eigen::seqN(n,n),Eigen::seqN(n,n))     = elem.shapeShapeInteg*frequency*frequency*massDensity;
                eigenMatMass(Eigen::seqN(2*n,n),Eigen::seqN(2*n,n)) = elem.shapeShapeInteg*frequency*frequency*massDensity;

                elem.calcGradGradIntegDirectional(0,0);
                eigenMatStiffness(Eigen::seqN(0,n),Eigen::seqN(0,n))     += elem.gradGradIntegDirectional*(lame1+2*lame2);
                eigenMatStiffness(Eigen::seqN(n,n),Eigen::seqN(n,n))     += elem.gradGradIntegDirectional*lame2;
                eigenMatStiffness(Eigen::seqN(2*n,n),Eigen::seqN(2*n,n)) += elem.gradGradIntegDirectional*lame2;
                
                elem.calcGradGradIntegDirectional(0,1);
                eigenMatStiffness(Eigen::seqN(0,n),Eigen::seqN(n,n))   += elem.gradGradIntegDirectional*lame1 
                                                                        + elem.gradGradIntegDirectional.transpose()*lame2;
                eigenMatStiffness(Eigen::seqN(n,n),Eigen::seqN(0,n))   += elem.gradGradIntegDirectional.transpose()*lame1 
                                                                        + elem.gradGradIntegDirectional*lame2;
                
                elem.calcGradGradIntegDirectional(1,1);
                eigenMatStiffness(Eigen::seqN(0,n),Eigen::seqN(0,n))     += elem.gradGradIntegDirectional*lame2;
                eigenMatStiffness(Eigen::seqN(n,n),Eigen::seqN(n,n))     += elem.gradGradIntegDirectional*(lame1+2*lame2);
                eigenMatStiffness(Eigen::seqN(2*n,n),Eigen::seqN(2*n,n)) += elem.gradGradIntegDirectional*lame2;

                elem.calcGradGradIntegDirectional(0,2);
                eigenMatStiffness(Eigen::seqN(0,n),Eigen::seqN(2*n,n)) += elem.gradGradIntegDirectional*lame1 
                                                                        + elem.gradGradIntegDirectional.transpose()*lame2;
                eigenMatStiffness(Eigen::seqN(2*n,n),Eigen::seqN(0,n)) += elem.gradGradIntegDirectional.transpose()*lame1 
                                                                        + elem.gradGradIntegDirectional*lame2;

                elem.calcGradGradIntegDirectional(1,2);
                eigenMatStiffness(Eigen::seqN(n,n),Eigen::seqN(2*n,n)) += elem.gradGradIntegDirectional*lame1 
                                                                        + elem.gradGradIntegDirectional.transpose()*lame2;
                eigenMatStiffness(Eigen::seqN(2*n,n),Eigen::seqN(n,n)) += elem.gradGradIntegDirectional.transpose()*lame1 
                                                                        + elem.gradGradIntegDirectional*lame2;

                elem.calcGradGradIntegDirectional(2,2);
                eigenMatStiffness(Eigen::seqN(0,n),Eigen::seqN(0,n))     += elem.gradGradIntegDirectional*lame2;
                eigenMatStiffness(Eigen::seqN(n,n),Eigen::seqN(n,n))     += elem.gradGradIntegDirectional*lame2;
                eigenMatStiffness(Eigen::seqN(2*n,n),Eigen::seqN(2*n,n)) += elem.gradGradIntegDirectional*(lame1+2*lame2);

                elem.calcGradPhysical(stdArrayNodes);

                for (int j = 0; j<n; j++)
                {
                    if (eigenArrayDirichletNodes(elemMeta.nodeSet[j],0) != 1)
                    {
                        for (int k = 0; k<n; k++)
                        {
                            if (eigenArrayDirichletNodes(elemMeta.nodeSet[k],0) != 1)
                            {

                                for (int l=0; l<3; ++l)
                                for (int m=0; m<3; ++m)
                                {
                                    stdVecSparseMatCoeffGlobalSysPrivate.emplace_back(Eigen::Triplet<double>(
                                        eigenArrayNewNodeIndices(elemMeta.nodeSet[j])+m*+numOfNodesReducedSystem,
                                        eigenArrayNewNodeIndices(elemMeta.nodeSet[k])+l*numOfNodesReducedSystem,
                                        eigenMatMass(j+m*n,k+l*n) + eigenMatStiffness(j+m*n,k+l*n)));

                                    stdVecSparseMatCoeffRhsTimeIntegPartPrivate.emplace_back(Eigen::Triplet<double>(
                                        eigenArrayNewNodeIndices(elemMeta.nodeSet[j])+m*+numOfNodesReducedSystem,
                                        eigenArrayNewNodeIndices(elemMeta.nodeSet[k])+l*numOfNodesReducedSystem,
                                        eigenMatMass(j+m*n,k+l*n)));
                                }
                            }
                            else
                            {
                                for (int l=0; l<3; ++l)
                                for (int m=0; m<3; ++m)
                                {
                                    stdVecSparseMatCoeffBoundAllocPrivate.emplace_back(Eigen::Triplet<double>(
                                        eigenArrayNewNodeIndices(elemMeta.nodeSet[j])+m*numOfNodesReducedSystem,
                                        eigenArrayDirichletNodes(elemMeta.nodeSet[k],1)+l*numOfBoundaries,
                                        -(eigenMatMass(j+m*n,k+l*n) + eigenMatStiffness(j+m*n,k+l*n))));

                                    stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate.emplace_back(Eigen::Triplet<double>(
                                        eigenArrayNewNodeIndices(elemMeta.nodeSet[j])+m*numOfNodesReducedSystem,
                                        eigenArrayDirichletNodes(elemMeta.nodeSet[k],1)+l*numOfBoundaries,
                                        eigenMatMass(j+m*n,k+l*n)));

                                }
                            }
                        }
                    }

                    // Stress calculation
                    for (int k = 0; k<n; k++)
                    {
                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j], // sigma_xx
                            elemMeta.nodeSet[k], // u
                            elem.gradPhysical[0](j,k)*(lame1+2*lame2)*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j], // sigma_xx
                            elemMeta.nodeSet[k]+numOfNodes, // v
                            elem.gradPhysical[1](j,k)*lame1*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j], // sigma_xx
                            elemMeta.nodeSet[k]+2*numOfNodes, // w
                            elem.gradPhysical[2](j,k)*lame1*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+numOfNodes, // sigma_xy
                            elemMeta.nodeSet[k], // u
                            elem.gradPhysical[1](j,k)*lame2*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+numOfNodes, // sigma_xy
                            elemMeta.nodeSet[k]+numOfNodes, // v
                            elem.gradPhysical[0](j,k)*lame2*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+2*numOfNodes, // sigma_yy
                            elemMeta.nodeSet[k], // u
                            elem.gradPhysical[0](j,k)*lame1*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+2*numOfNodes, // sigma_yy
                            elemMeta.nodeSet[k]+numOfNodes, // v
                            elem.gradPhysical[1](j,k)*(2*lame2+lame1)*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+2*numOfNodes, // sigma_yy
                            elemMeta.nodeSet[k]+2*numOfNodes, // w
                            elem.gradPhysical[2](j,k)*lame1*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+3*numOfNodes, // sigma_xz
                            elemMeta.nodeSet[k], // u
                            elem.gradPhysical[2](j,k)*lame2*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+3*numOfNodes, // sigma_xz
                            elemMeta.nodeSet[k]+2*numOfNodes, // w
                            elem.gradPhysical[0](j,k)*lame2*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+4*numOfNodes, // sigma_yz
                            elemMeta.nodeSet[k]+numOfNodes, // u
                            elem.gradPhysical[2](j,k)*lame2*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+4*numOfNodes, // sigma_yz
                            elemMeta.nodeSet[k]+2*numOfNodes, // w
                            elem.gradPhysical[1](j,k)*lame2*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+5*numOfNodes, // sigma_zz
                            elemMeta.nodeSet[k], // u
                            elem.gradPhysical[0](j,k)*lame1*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+5*numOfNodes, // sigma_zz
                            elemMeta.nodeSet[k]+numOfNodes, // v
                            elem.gradPhysical[1](j,k)*lame1*eigenArrayNodalWeights(elemMeta.nodeSet[j])));

                        stdVecSparseMatCoeffStressesPrivate.emplace_back(Eigen::Triplet<double>(
                            elemMeta.nodeSet[j]+5*numOfNodes, // sigma_zz
                            elemMeta.nodeSet[k]+2*numOfNodes, // w
                            elem.gradPhysical[2](j,k)*(2*lame2+lame1)*eigenArrayNodalWeights(elemMeta.nodeSet[j])));
                    }
                }
            }, finiteElementTypes[elemMeta.type]);
        }

        #pragma omp critical
        {
            mergeVec(stdVecSparseMatCoeffGlobalSys,               stdVecSparseMatCoeffGlobalSysPrivate);
            mergeVec(stdVecSparseMatCoeffRhsTimeIntegPart,        stdVecSparseMatCoeffRhsTimeIntegPartPrivate);
            mergeVec(stdVecSparseMatCoeffBoundAlloc,              stdVecSparseMatCoeffBoundAllocPrivate);
            mergeVec(stdVecSparseMatCoeffBoundAllocTimeIntegPart, stdVecSparseMatCoeffBoundAllocTimeIntegPartPrivate);
            mergeVec(stdVecSparseMatCoeffStresses,                stdVecSparseMatCoeffStressesPrivate);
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

    eigenSparseMatStresses.setFromTriplets(
        stdVecSparseMatCoeffStresses.begin(), 
        stdVecSparseMatCoeffStresses.end());

    // ---- Initialise viennaCL Objects ----
    viennacl::vector<double> vclVecGlobalSysSol = copyFromEigen(eigenArrayGlobalSysSol);
    viennacl::vector<double> vclVecGlobalSysSolOld = copyFromEigen(eigenArrayGlobalSysSol);
    viennacl::vector<double> vclVecGlobalSysRhsBoundaryPart(numOfNodesReducedSystem*3);
    viennacl::vector<double> vclVecGlobalSysRhs(numOfNodesReducedSystem*3);
    viennacl::vector<double> vclVecDisplacements(numOfNodes*3);
    viennacl::vector<double> vclVecStresses(numOfNodes*6);
    viennacl::compressed_matrix<double> vclSparseMatGlobalSys = copyFromEigen(eigenSparseMatGlobalSys);
    viennacl::compressed_matrix<double> vclSparseMatGlobalSysRhsTimeIntegPart = copyFromEigen(eigenSparseMatGlobalSysRhsTimeIntegPart);
    viennacl::compressed_matrix<double> vclSparseMatStresses = copyFromEigen(eigenSparseMatStresses);

    // ---- Setting up Solver ----
    viennacl::linalg::cg_tag solverTagCg(solverTolerance);
    viennacl::linalg::cg_solver<viennacl::vector<double> > vclSolver(solverTagCg);
    viennacl::linalg::jacobi_precond<viennacl::compressed_matrix<double> > precond(vclSparseMatGlobalSys, viennacl::linalg::jacobi_tag());

    // ---- generating output file ----
    OutputFileWriter outputFileWriter(outputPath.string());
    outputFileWriter.writeSimulationParameters(numOfVariables,numOfNodes,numOfTimeSteps,frequency);
    outputFileWriter.writeToOutputFile(0,eigenArrayOutput); // write initial conditions to output file
    outputFileWriter.writeToOutputFile(1,eigenArrayOutput);

    // ---- time loop ----
    for (int k=2; k<numOfTimeSteps; k++)
    {
        eigenVecRhsBoundaryConditionPart = eigenSparseMatBoundAlloc*eigenMatBoundaryLoads(Eigen::placeholders::all,k) 
                                         + eigenSparseMatBoundAllocTimeIntegPart*(2*eigenMatBoundaryLoads(Eigen::placeholders::all,k-1) -
                                                                                    eigenMatBoundaryLoads(Eigen::placeholders::all,k-2));
        
        viennacl::copy(eigenVecRhsBoundaryConditionPart, vclVecGlobalSysRhsBoundaryPart);

        vclVecGlobalSysRhs    = 2*vclVecGlobalSysSol - vclVecGlobalSysSolOld;
        vclVecGlobalSysRhs    = viennacl::linalg::prod(vclSparseMatGlobalSysRhsTimeIntegPart,vclVecGlobalSysRhs) + vclVecGlobalSysRhsBoundaryPart;
        vclVecGlobalSysSolOld = vclVecGlobalSysSol;

        vclSolver.set_initial_guess(vclVecGlobalSysSol);
        vclVecGlobalSysSol = vclSolver(vclSparseMatGlobalSys,vclVecGlobalSysRhs,precond);

        viennacl::copy(vclVecGlobalSysSol,eigenArrayGlobalSysSol);

        #pragma omp parallel for
        for (int i=0; i<numOfNodes; i++)
        {
            if (eigenArrayDirichletNodes(i,0) != 1)
            {
                eigenArrayDisplacement(i)              = eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i));
                eigenArrayDisplacement(i+numOfNodes)   = eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i)+numOfNodesReducedSystem);
                eigenArrayDisplacement(i+2*numOfNodes) = eigenArrayGlobalSysSol(eigenArrayNewNodeIndices(i)+2*numOfNodesReducedSystem);
            }
            else
            {
                eigenArrayDisplacement(i)              = eigenMatBoundaryLoads(eigenArrayDirichletNodes(i,1),k);
                eigenArrayDisplacement(i+numOfNodes)   = eigenMatBoundaryLoads(eigenArrayDirichletNodes(i,1)+numOfBoundaries,k);
                eigenArrayDisplacement(i+2*numOfNodes) = eigenMatBoundaryLoads(eigenArrayDirichletNodes(i,1)+2*numOfBoundaries,k);
            }
        }

        viennacl::copy(eigenArrayDisplacement, vclVecDisplacements);
        vclVecStresses = viennacl::linalg::prod(vclSparseMatStresses,vclVecDisplacements);
        viennacl::copy(vclVecStresses,eigenArrayStresses);
        
        #pragma omp parallel for
        for (int i=0; i<numOfNodes; i++)
        {
                eigenArrayOutput(i)              = mesh.nodeCoordinates[i][0] + eigenArrayDisplacement(i) ;
                eigenArrayOutput(i+numOfNodes)   = mesh.nodeCoordinates[i][1] + eigenArrayDisplacement(i+numOfNodes);
                eigenArrayOutput(i+2*numOfNodes) = mesh.nodeCoordinates[i][2] + eigenArrayDisplacement(i+2*numOfNodes) ;
                eigenArrayOutput(i+3*numOfNodes) = eigenArrayStresses(i);
                eigenArrayOutput(i+4*numOfNodes) = eigenArrayStresses(i+numOfNodes);
                eigenArrayOutput(i+5*numOfNodes) = eigenArrayStresses(i+2*numOfNodes);
                eigenArrayOutput(i+6*numOfNodes) = eigenArrayStresses(i+3*numOfNodes);
                eigenArrayOutput(i+7*numOfNodes) = eigenArrayStresses(i+4*numOfNodes);
                eigenArrayOutput(i+8*numOfNodes) = eigenArrayStresses(i+5*numOfNodes);
                eigenArrayOutput(i+9*numOfNodes) = std::sqrt(                                 // Van der Mises Stress 
                    eigenArrayStresses(i)*eigenArrayStresses(i) +                             // sigma_xx²
                    eigenArrayStresses(i+2*numOfNodes)*eigenArrayStresses(i+2*numOfNodes) +   // signa_yy²
                    eigenArrayStresses(i+5*numOfNodes)*eigenArrayStresses(i+5*numOfNodes) -   // sigma_zz²                                  
                    eigenArrayStresses(i)*eigenArrayStresses(i+2*numOfNodes) -                // sigma_xx*sigma_yy 
                    eigenArrayStresses(i)*eigenArrayStresses(i+5*numOfNodes) -                // sigma_xx*sigma_zz
                    eigenArrayStresses(i+2*numOfNodes)*eigenArrayStresses(i+5*numOfNodes) +   // sigma_yy*sigma_zz
                    3*eigenArrayStresses(i+numOfNodes)*eigenArrayStresses(i+numOfNodes) +     // sigma_xy² 
                    3*eigenArrayStresses(i+3*numOfNodes)*eigenArrayStresses(i+3*numOfNodes) + // sigma_xz² 
                    3*eigenArrayStresses(i+4*numOfNodes)*eigenArrayStresses(i+4*numOfNodes)); // sigma_yz²     
        }
        outputFileWriter.writeToOutputFile(k,eigenArrayOutput);
    }
    outputFileWriter.closeOutputFile();
    return 0;
}