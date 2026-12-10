#include <array>          
#include "Eigen/Core" 
#include "elements2d.h"

void Triangle3::setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes)
{
    detJ = stdArrayNodes[0](0)*(stdArrayNodes[1](1)-stdArrayNodes[2](1)) +
        stdArrayNodes[1](0)*(stdArrayNodes[2](1)-stdArrayNodes[0](1)) +
        stdArrayNodes[2](0)*(stdArrayNodes[0](1)-stdArrayNodes[1](1));



    invJ << (stdArrayNodes[2](1)-stdArrayNodes[0](1))/detJ, (stdArrayNodes[0](1)-stdArrayNodes[1](1))/detJ,
            (stdArrayNodes[0](0)-stdArrayNodes[2](0))/detJ, (stdArrayNodes[1](0)-stdArrayNodes[0](0))/detJ;

    shapeGradPhysical = invJ*shapeGradNodal;
}

void Triangle3::calcShapeInteg(){}

void Triangle3::calcShapeShapeInteg()
{
    shapeShapeInteg = shapeShapeIntegBase*detJ;
}

void Triangle3::calcGradGradIntegDirectional(int alpha, int beta)
{
    gradGradIntegDirectional = 0.5*detJ*shapeGradPhysical.row(alpha).transpose()*shapeGradPhysical.row(beta);
}

void Triangle3::calcGradGradIntegLaplace()
{
    gradGradIntegLaplace = 0.5*detJ*shapeGradPhysical.transpose()*shapeGradPhysical;
}

void Triangle3::calcGradPhysical(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes)
{
    gradPhysical[0] << shapeGradPhysical(0,0), shapeGradPhysical(0,1), shapeGradPhysical(0,2),
                       shapeGradPhysical(0,0), shapeGradPhysical(0,1), shapeGradPhysical(0,2),
                       shapeGradPhysical(0,0), shapeGradPhysical(0,1), shapeGradPhysical(0,2);
                           
    gradPhysical[1] << shapeGradPhysical(1,0), shapeGradPhysical(1,1), shapeGradPhysical(1,2),
                       shapeGradPhysical(1,0), shapeGradPhysical(1,1), shapeGradPhysical(1,2),
                       shapeGradPhysical(1,0), shapeGradPhysical(1,1), shapeGradPhysical(1,2);
}