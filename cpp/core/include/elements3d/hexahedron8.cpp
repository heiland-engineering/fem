#include <array>          
#include "Eigen/Core" 
#include "elements3d.h"

Eigen::Matrix<double, 3, 8> Hexahedron8::calcShapeGradNodal(double xi, double eta, double zeta)
{
    Eigen::Matrix<double, 3, 8> shapeGradNodal;

    shapeGradNodal.row(0) << -0.125*(1-eta)*(1-zeta), 0.125*(1-eta)*(1-zeta), 0.125*(1+eta)*(1-zeta), -0.125*(1+eta)*(1-zeta),
                             -0.125*(1-eta)*(1+zeta), 0.125*(1-eta)*(1+zeta), 0.125*(1+eta)*(1+zeta), -0.125*(1+eta)*(1+zeta);
    shapeGradNodal.row(1) << -0.125*(1-xi)*(1-zeta), -0.125*(1+xi)*(1-zeta),  0.125*(1+xi)*(1-zeta),   0.125*(1-xi)*(1-zeta),
                             -0.125*(1-xi)*(1+zeta), -0.125*(1+xi)*(1+zeta),  0.125*(1+xi)*(1+zeta),   0.125*(1-xi)*(1+zeta);
    shapeGradNodal.row(2) << -0.125*(1-xi)*(1-eta),  -0.125*(1+xi)*(1-eta),  -0.125*(1+xi)*(1+eta),   -0.125*(1-xi)*(1+eta),
                              0.125*(1-xi)*(1-eta),   0.125*(1+xi)*(1-eta),   0.125*(1+xi)*(1+eta),    0.125*(1-xi)*(1+eta);
    
    return shapeGradNodal;
}

Hexahedron8::Hexahedron8() // constructor for precomputations
{
    int index;
    Eigen::Matrix<double, 1, 8> shapeFunction;

    for (int i=0; i<3; i++)
    for (int j=0; j<3; j++)
    for (int k=0; k<3; k++)
    {
        const double& xi   = gaussPoints[i];
        const double& eta  = gaussPoints[j];
        const double& zeta = gaussPoints[k];

        index = i*9+j*3+k;

        shapeFunction << 0.125*(1-xi)*(1-eta)*(1-zeta),
                         0.125*(1+xi)*(1-eta)*(1-zeta),
                         0.125*(1+xi)*(1+eta)*(1-zeta),
                         0.125*(1-xi)*(1+eta)*(1-zeta),
                         0.125*(1-xi)*(1-eta)*(1+zeta),
                         0.125*(1+xi)*(1-eta)*(1+zeta),
                         0.125*(1+xi)*(1+eta)*(1+zeta),
                         0.125*(1-xi)*(1+eta)*(1+zeta);

        shapeGradNodalPrecomputed[index] = calcShapeGradNodal(xi,eta,zeta);

        shapeShapePrecomputed[index] = shapeFunction.transpose()*shapeFunction;
    }
}

void Hexahedron8::setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& stdArrayNodes)
{
    Eigen::Matrix<double, 3, 8> eigenMatNodes {{stdArrayNodes[0](0), stdArrayNodes[1](0), stdArrayNodes[2](0), stdArrayNodes[3](0),
                                                stdArrayNodes[4](0), stdArrayNodes[5](0), stdArrayNodes[6](0), stdArrayNodes[7](0)},
                                                {stdArrayNodes[0](1), stdArrayNodes[1](1), stdArrayNodes[2](1), stdArrayNodes[3](1),
                                                stdArrayNodes[4](1), stdArrayNodes[5](1), stdArrayNodes[6](1), stdArrayNodes[7](1)},
                                                {stdArrayNodes[0](2), stdArrayNodes[1](2), stdArrayNodes[2](2), stdArrayNodes[3](2),
                                                stdArrayNodes[4](2), stdArrayNodes[5](2), stdArrayNodes[6](2), stdArrayNodes[7](2)}};

    Eigen::Matrix<double, 3, 3> eigenMatJ;

    for (int i=0; i<27; i++)
    {
        eigenMatJ = eigenMatNodes * shapeGradNodalPrecomputed[i].transpose();

        detJ[i] = eigenMatJ.determinant();

        shapeGradPhysicalPrecomputed[i] = eigenMatJ.inverse().transpose()*shapeGradNodalPrecomputed[i];
    }
}

void Hexahedron8::calcShapeInteg(){}

void Hexahedron8::calcShapeShapeInteg()
{
    shapeShapeInteg.setZero();

    for (int i=0; i<27; i++) // 3x3x3 Gauss Quadrature
    {
        shapeShapeInteg.noalias() +=  gaussWeights[i]*shapeShapePrecomputed[i]*detJ[i];
    }
}

void Hexahedron8::calcGradGradIntegDirectional(int alpha, int beta)
{
    gradGradIntegDirectional.setZero();;

    for (int i=0; i<27; i++) // 3x3x3 Gauss Quadrature
    {
        gradGradIntegDirectional.noalias() +=  gaussWeights[i]*shapeGradPhysicalPrecomputed[i].row(alpha).transpose()*shapeGradPhysicalPrecomputed[i].row(beta)*detJ[i];
    }
}

void Hexahedron8::calcGradGradIntegLaplace()
{
    gradGradIntegLaplace.setZero();;

    for (int i=0; i<27; i++) // 3x3x3 Gauss Quadrature
    {
        gradGradIntegLaplace.noalias() +=  gaussWeights[i]*shapeGradPhysicalPrecomputed[i].transpose()*shapeGradPhysicalPrecomputed[i]*detJ[i];
    }
}

void Hexahedron8::calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes)
{
    Eigen::Matrix<double, 3, 8> eigenMatNodes {{nodes[0](0), nodes[1](0), nodes[2](0), nodes[3](0),
                                                nodes[4](0), nodes[5](0), nodes[6](0), nodes[7](0)},
                                                {nodes[0](1), nodes[1](1), nodes[2](1), nodes[3](1),
                                                nodes[4](1), nodes[5](1), nodes[6](1), nodes[7](1)},
                                                {nodes[0](2), nodes[1](2), nodes[2](2), nodes[3](2),
                                                nodes[4](2), nodes[5](2), nodes[6](2), nodes[7](2)}};

    Eigen::Matrix<double, 3, 3> matJ;
    Eigen::Matrix<double, 3, 8> gradPhysicalTemp;

    for (int i=0; i<8; i++)
    {
        Eigen::Map<const Eigen::Matrix<double,3,8,Eigen::RowMajor>> eigenMatGradNodal(gradNodal[i].data());

        matJ = eigenMatNodes * eigenMatGradNodal.transpose();

        gradPhysicalTemp = matJ.inverse().transpose()*eigenMatGradNodal;

        gradPhysical[0].row(i) = gradPhysicalTemp.row(0);
        gradPhysical[1].row(i) = gradPhysicalTemp.row(1);
        gradPhysical[2].row(i) = gradPhysicalTemp.row(2);
    }
}