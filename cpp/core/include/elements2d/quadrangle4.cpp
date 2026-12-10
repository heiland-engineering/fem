#include <array>          
#include "Eigen/Core" 
#include "elements2d.h"

Eigen::Matrix<double, 2, 4> Quadrangle4::calcShapeGradNodal(double xi, double eta)
{
    Eigen::Matrix<double, 2, 4> shapeGradNodal {{-0.25*(1-eta), 0.25*(1-eta), 0.25*(1+eta), -0.25*(1+eta)},
                                                {-0.25*(1-xi), -0.25*(1+xi),  0.25*(1+xi),   0.25*(1-xi)}};
    return shapeGradNodal;
}

Quadrangle4::Quadrangle4() // constructor for precomputations
{
    int index;
    Eigen::Matrix<double, 1, 4> shapeFunction;

    for (int i=0; i<3; i++)
    for (int j=0; j<3; j++)
    {
        const double& xi  = gaussPoints[i];
        const double& eta = gaussPoints[j];

        index = i*3+j;

        shapeFunction << 0.25*(1-xi)*(1-eta), 0.25*(1+xi)*(1-eta), 0.25*(1+xi)*(1+eta), 0.25*(1-xi)*(1+eta);

        shapeGradNodalPrecomputed[index] = calcShapeGradNodal(xi,eta);

        shapeShapePrecomputed[index] = shapeFunction.transpose()*shapeFunction;
    }
}

void Quadrangle4::setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes)
{
    double dxdxi;
    double dxdeta;
    double dydxi;
    double dydeta;

    Eigen::Matrix<double, 2, 4> eigenMatNodes {{stdArrayNodes[0](0), stdArrayNodes[1](0), stdArrayNodes[2](0), stdArrayNodes[3](0)},
                                                {stdArrayNodes[0](1), stdArrayNodes[1](1), stdArrayNodes[2](1), stdArrayNodes[3](1)}};

    Eigen::Matrix<double, 2, 2> invJ;

    for (int i=0; i<9; i++)
    {
        dxdxi  = shapeGradNodalPrecomputed[i].row(0).dot(eigenMatNodes.row(0));
        dxdeta = shapeGradNodalPrecomputed[i].row(1).dot(eigenMatNodes.row(0));
        dydxi  = shapeGradNodalPrecomputed[i].row(0).dot(eigenMatNodes.row(1));
        dydeta = shapeGradNodalPrecomputed[i].row(1).dot(eigenMatNodes.row(1));

        detJ[i] = dxdxi*dydeta - dxdeta*dydxi;

        invJ << dydeta/detJ[i], -dydxi/detJ[i],
               -dxdeta/detJ[i],  dxdxi/detJ[i];

        shapeGradPhysicalPrecomputed[i] = invJ*shapeGradNodalPrecomputed[i];
    }
}

void Quadrangle4::calcShapeInteg(){}

void Quadrangle4::calcShapeShapeInteg()
{
    shapeShapeInteg.setZero();

    for (int i=0; i<9; i++) // 3x3 Gauss Quadrature
    {
        shapeShapeInteg.noalias() +=  gaussWeights[i]*shapeShapePrecomputed[i]*detJ[i];
    }
}

void Quadrangle4::calcGradGradIntegDirectional(int alpha, int beta)
{
    gradGradIntegDirectional.setZero();;

    for (int i=0; i<9; i++) // 3x3 Gauss Quadrature
    {
        gradGradIntegDirectional.noalias() +=  gaussWeights[i]*shapeGradPhysicalPrecomputed[i].row(alpha).transpose()*shapeGradPhysicalPrecomputed[i].row(beta)*detJ[i];
    }
}

void Quadrangle4::calcGradGradIntegLaplace()
{
    gradGradIntegLaplace.setZero();;

    for (int i=0; i<9; i++) // 3x3 Gauss Quadrature
    {
        gradGradIntegLaplace.noalias() +=  gaussWeights[i]*shapeGradPhysicalPrecomputed[i].transpose()*shapeGradPhysicalPrecomputed[i]*detJ[i];
    }
}


void Quadrangle4::calcGradPhysical(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes)
{
    double dxdxi;
    double dxdeta;
    double dydxi;
    double dydeta;

    Eigen::Matrix<double, 2, 4> eigenMatNodes {{stdArrayNodes[0](0), stdArrayNodes[1](0), stdArrayNodes[2](0), stdArrayNodes[3](0)},
                                                {stdArrayNodes[0](1), stdArrayNodes[1](1), stdArrayNodes[2](1), stdArrayNodes[3](1)}};

    Eigen::Matrix<double, 2, 2> invJ;
    double detJ;
    Eigen::Matrix<double, 2, 4> gradPhysicalTemp;

    for (int i=0; i<4; i++)
    {
        Eigen::Map<const Eigen::Matrix<double,2,4,Eigen::RowMajor>> eigenMatGradNodal(gradNodal[i].data());

        dxdxi  = eigenMatGradNodal.row(0).dot(eigenMatNodes.row(0));
        dxdeta = eigenMatGradNodal.row(1).dot(eigenMatNodes.row(0));
        dydxi  = eigenMatGradNodal.row(0).dot(eigenMatNodes.row(1));
        dydeta = eigenMatGradNodal.row(1).dot(eigenMatNodes.row(1));

        detJ = dxdxi*dydeta - dxdeta*dydxi;

        invJ << dydeta, -dydxi,
               -dxdeta,  dxdxi;

        gradPhysicalTemp = invJ*eigenMatGradNodal;

        gradPhysical[0].row(i) = gradPhysicalTemp.row(0);
        gradPhysical[1].row(i) = gradPhysicalTemp.row(1);
    }
}