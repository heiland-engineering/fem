#include <array>          
#include "Eigen/Core" 
#include "elements3d.h"

 Quadrangle4::Quadrangle4() // constructor for precomputations
{
    int index;

    for (int i=0; i<2; i++)
    for (int j=0; j<2; j++)
    {
        const double& xi   = gaussPoints[i];
        const double& eta  = gaussPoints[j]; // zeta = -1

        index = i*2+j;

        stdArrayShapeFunctions[index] << 0.25*(1-xi)*(1-eta),
                                         0.25*(1+xi)*(1-eta),
                                         0.25*(1+xi)*(1+eta),
                                         0.25*(1-xi)*(1+eta);

        stdArrayShapeFunctionsGradient[index].row(0) << -0.25*(1-eta), 0.25*(1-eta), 0.25*(1+eta), -0.25*(1+eta);
        stdArrayShapeFunctionsGradient[index].row(1) << -0.25*(1-xi), -0.25*(1+xi),  0.25*(1+xi),   0.25*(1-xi);

        stdArrayShapeFunctionsOuterProduct[index] = stdArrayShapeFunctions[index].transpose()*stdArrayShapeFunctions[index];
    }
}

void Quadrangle4::setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& stdArrayNodes)
{
    Eigen::Matrix<double, 3, 4> eigenMatNodes {{stdArrayNodes[0](0), stdArrayNodes[1](0), stdArrayNodes[2](0), stdArrayNodes[3](0)},
                                                {stdArrayNodes[0](1), stdArrayNodes[1](1), stdArrayNodes[2](1), stdArrayNodes[3](1)},
                                                {stdArrayNodes[0](2), stdArrayNodes[1](2), stdArrayNodes[2](2), stdArrayNodes[3](2)}};

    Eigen::Matrix<double, 3, 2> eigenMatJ;

    for (int i=0; i<4; i++)
    {
        eigenMatJ = eigenMatNodes * stdArrayShapeFunctionsGradient[i].transpose();

        Js[i] = eigenMatJ.col(0).cross(eigenMatJ.col(1)).norm();
    }
}

void Quadrangle4::calcShapeInteg()
{
    shapeInteg.setZero();

    for (int i=0; i<4; i++) // 2x2 Gauss Quadrature
    {
        shapeInteg.noalias() += stdArrayShapeFunctions[i].transpose()*Js[i];
    }
}

void Quadrangle4::calcShapeShapeInteg()
{
    shapeShapeInteg.setZero();

    for (int i=0; i<4; i++) // 2x2 Gauss Quadrature
    {
        shapeShapeInteg.noalias() +=  stdArrayShapeFunctionsOuterProduct[i]*Js[i];
    }
}

void Quadrangle4::calcGradGradIntegDirectional(int alpha, int beta){}
void Quadrangle4::calcGradGradIntegLaplace(){}
void Quadrangle4::calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes){}