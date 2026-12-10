#include <array>          
#include "Eigen/Core" 
#include "elements3d.h"
    
void Triangle3::setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& stdArrayNodes)
{
    faceArea = 0.5*((stdArrayNodes[1]-stdArrayNodes[0]).cross(stdArrayNodes[2]-stdArrayNodes[0]).norm());
}

void Triangle3::calcShapeInteg()
{
    shapeInteg << 1./3.*faceArea, 1./3.*faceArea, 1./3.*faceArea ;
}

void Triangle3::calcShapeShapeInteg()
{
    shapeShapeInteg = faceArea*eigenMatMassBase;
}

void Triangle3::calcGradGradIntegDirectional(int alpha, int beta){}
void Triangle3::calcGradGradIntegLaplace(){};
void Triangle3::calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes){}