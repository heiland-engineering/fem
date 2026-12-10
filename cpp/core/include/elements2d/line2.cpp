#include <array>          
#include "Eigen/Core" 
#include "elements2d.h"
    
void Line2::setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& nodes)
{
    length = (nodes[1]-nodes[0]).norm();
}

void Line2::calcShapeInteg()
{
    shapeInteg << 0.5*length, 0.5*length;
}

void Line2::calcShapeShapeInteg()
{
    shapeShapeInteg << length/3, length/6,
                       length/6, length/3;
}

void Line2::calcGradGradIntegDirectional(int alpha, int beta){}

void Line2::calcGradGradIntegLaplace(){}

void Line2::calcGradPhysical(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes){}