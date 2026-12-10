
/**
 * @param mesh          Reference to the mesh object from which Dirichlet
 *                      nodes are extracted.
 * @param physicalTags  Pointer to an array of physical tags identifying
 *                      the boundary regions.
 * @param boundaryTypes Pointer to an array of integers specifying the type
 *                      of boundary condition for each tagged region.
 * @return              Eigen::Array<int, -1, 2> A dynamically-sized Eigen array with 2
 *                      columns. The first column holds a 1 in case the associated node is a dirichlet node. The second column holds the
 *                      associated boundary index for the node.
 */
Eigen::Array<int, -1, 2> getDirichletNodes(const Mesh& mesh, const std::span<const int> physicalTags, const std::span<const int> boundaryTypes)
{
    Eigen::Array<int, -1, 2> dirichletNodes = Eigen::Array<int, -1, 2>::Zero(mesh.numOfNodes,2);

    #pragma omp parallel for
    for (int i=0; i<mesh.numOfBoundaryElements; i++)
    for (int j=0; j<mesh.numOfBoundaries; j++)
    {
        if ((mesh.elements[i].id == physicalTags[j]) && (boundaryTypes[j] == 1))
        {
            for (int k=0; k<mesh.elements[i].nodeSetCount; k++)
            {
                dirichletNodes(mesh.elements[i].nodeSet[k],0) = 1;
                dirichletNodes(mesh.elements[i].nodeSet[k],1) = j;
            }
            break;
        }
    }
    return dirichletNodes;
 }

/**
 * @param mesh          Reference to the mesh object from which Dirichlet
 *                      nodes are extracted.
 * @param physicalTags  Pointer to an array of physical tags identifying
 *                      the boundary regions.
 * @param boundaryTypes Pointer to an array of integers specifying the type
 *                      of boundary condition for each tagged region.
 * @return              std::vector<std::array<int, 2>> A dynamically-sized std::vector object with 2
 *                      columns. It saves for each boundary element with neumann boundary conditions the associated element index and boundary id. 
 */
std::vector<std::array<int, 2>> getBoundaryElementsNeumann(const Mesh& mesh, const std::span<const int> physicalTags, const std::span<const int> boundaryTypes)
  {
    std::vector<std::array<int, 2>> boundaryElementsNeumann;
    for (int i=0; i<mesh.numOfBoundaryElements; i++)
    for (int j=0; j<mesh.numOfBoundaries; j++)
    {
        if ((physicalTags[j] == mesh.elements[i].id) && (boundaryTypes[j] == 2))
        {
            boundaryElementsNeumann.push_back({i,j});
            break;
        }
    }
    return boundaryElementsNeumann;
  }


/**
 * @param mesh           Reference to the mesh object from which Dirichlet
 *                       nodes are extracted.
 * @param dirichletNodes A dynamically-sized Eigen array with 2
 *                       columns. The first column holds a 1 in case the associated node is a dirichlet node. The second column holds the
 *                       associated boundary index for the node.
 * @return               Eigen::Array<int, -1, 1> A dynamically-sized array storing for each global node its index in the by dirichlet nodes reduced system
 */
Eigen::Array<int, -1, 1> calcNewNodeIndices(Mesh& mesh, Eigen::Array<int, -1, 2> dirichletNodes)
{
    Eigen::Array<int, -1, 1> newNodeIndices(mesh.numOfNodes);

    #pragma omp parallel for
    for (int i=0; i<mesh.numOfNodes; i++)
    {
        newNodeIndices(i) = i;
    }

    for (int i=0; i<mesh.numOfBoundaryNodes; i++)
    {
        if (dirichletNodes(i,0) == 1)
        {
            newNodeIndices(Eigen::seq(i+1,mesh.numOfNodes-1)) -=1;
        }
    }
    return newNodeIndices;
}

/**
 * @param mesh           Reference to the mesh object from which Dirichlet
 *                       nodes are extracted.
 * @return               Eigen::Array<double, -1, 1> A dynamically-sized array storing for each global node its weight.
 *                       Each weight corresponds to the reciprocal of the sum of all elements in the set containing the node.
 */
 Eigen::Array<double, -1, 1> calcNodalWeights(Mesh& mesh)
 {
    Eigen::Array<double, -1, 1> nodalWeights = Eigen::Array<double, -1, 1>::Zero(mesh.numOfNodes);
    for (int i=mesh.numOfBoundaryElements; i<mesh.numOfElements; i++)
    {
        int& n = mesh.elements[i].nodeSetCount;

        for (int j = 0; j<n; j++)
        {
            nodalWeights(mesh.elements[i].nodeSet[j]) += 1.;
        }
    }
    nodalWeights = 1./nodalWeights;

    return nodalWeights;
}

void mergeVec(auto& dest, auto& src)
{
    dest.insert(dest.end(),
    std::make_move_iterator(src.begin()),
    std::make_move_iterator(src.end()));
}

viennacl::compressed_matrix<double> copyFromEigen(Eigen::SparseMatrix<double, Eigen::RowMajor>& eigenSparseMat)
{
    viennacl::compressed_matrix<double> vclSparseMat;
    viennacl::copy(eigenSparseMat, vclSparseMat);
    return vclSparseMat;
}

viennacl::vector<double> copyFromEigen( Eigen::Array<double, -1, 1>& eigenArray)
{
    viennacl::vector<double> vclVec;
    viennacl::copy(eigenArray, vclVec);
    return vclVec;
}
    