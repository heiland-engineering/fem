#include <array>          
#include "Eigen/Core" 
#include "elements3d.h"

void Line2::setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes){};
void Line2::calcShapeInteg(){};
void Line2::calcShapeShapeInteg(){};
void Line2::calcGradGradIntegDirectional(int alpha, int beta){}
void Line2::calcGradGradIntegLaplace(){};
void Line2::calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes){}