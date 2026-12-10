#include <array>          
#include "Eigen/Core" 
#include "elements3d.h"

void Tetrahedron4::setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes)
{
    matJ.col(0) = nodes[1] - nodes[0];
    matJ.col(1) = nodes[2] - nodes[0];
    matJ.col(2) = nodes[3] - nodes[0];

    detJ = matJ.determinant();
    invJ = matJ.inverse();

    shapeGradPhysical = invJ.transpose()*shapeGradNodal;
}

void Tetrahedron4::calcShapeInteg(){}

void Tetrahedron4::calcShapeShapeInteg()
{
    shapeShapeInteg = eigenMatMassBase*std::abs(detJ);
}

void Tetrahedron4::calcGradGradIntegDirectional(int alpha, int beta)
{
    gradGradIntegDirectional = 1./6. * std::abs(detJ)*shapeGradPhysical.row(alpha).transpose()*shapeGradPhysical.row(beta);
}

void Tetrahedron4::calcGradGradIntegLaplace()
{
    gradGradIntegLaplace = 1./6.* std::abs(detJ)*shapeGradPhysical.transpose()*shapeGradPhysical;
}

void Tetrahedron4::calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes)
{
    for (int i=0; i<3; ++i)
    {
        gradPhysical[i] << shapeGradPhysical(i,0), shapeGradPhysical(i,1), shapeGradPhysical(i,2), shapeGradPhysical(i,3),
                           shapeGradPhysical(i,0), shapeGradPhysical(i,1), shapeGradPhysical(i,2), shapeGradPhysical(i,3),
                           shapeGradPhysical(i,0), shapeGradPhysical(i,1), shapeGradPhysical(i,2), shapeGradPhysical(i,3),
                           shapeGradPhysical(i,0), shapeGradPhysical(i,1), shapeGradPhysical(i,2), shapeGradPhysical(i,3);
    }       
}