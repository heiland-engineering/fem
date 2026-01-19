#include <variant>

class Line2
{
private:
    double length;

public:
    // Methods
    Eigen::Matrix<double, 2, 1> eigenVecLinInteg;
    Eigen::Matrix<double, 2, 2> eigenMatQuadInteg;
    Eigen::Matrix<double, 2, 2> eigenMatQuadIntegGrad;

    int getDegreeOfFreedom()
    {
        return 2;
    }

    void setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& nodes)
    {
        length = (nodes[1]-nodes[0]).norm();
    }

    void calcLinInteg()
    {
        eigenVecLinInteg << 0.5*length, 0.5*length;
    }


    void calcQuadInteg()
    {
        eigenMatQuadInteg << length/3, length/6,
                             length/6, length/3;

    }

    void calcQuadIntegGrad()
    {
    }
};

class Triangle3
{
private:
    double detJ;
    const Eigen::Matrix<double, 2, 3> eigenMatFormFunctionGradient  {{-1, 1, 0},
                                                                     {-1, 0, 1}};
    const Eigen::Matrix<double, 3, 3> eigenMatMassBase {{2./24., 1./24., 1./24.},
                                                        {1./24., 2./24., 1./24.},
                                                        {1./24., 1./24., 2./24.}};
    Eigen::Matrix<double, 2, 2> eigenMatInvJ;
    Eigen::Matrix<double, 2, 3> eigenMatInvJdotB;



public:
    Eigen::Matrix<double, 3, 1> eigenVecLinInteg;
    Eigen::Matrix<double, 3, 3> eigenMatQuadInteg;
    Eigen::Matrix<double, 3, 3> eigenMatQuadIntegGrad;

    // Methods
    int getDegreeOfFreedom()
    {
        return 3;
    }

    void setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes)
    {
        detJ = stdArrayNodes[0](0)*(stdArrayNodes[1](1)-stdArrayNodes[2](1)) +
               stdArrayNodes[1](0)*(stdArrayNodes[2](1)-stdArrayNodes[0](1)) +
               stdArrayNodes[2](0)*(stdArrayNodes[0](1)-stdArrayNodes[1](1));

        eigenMatInvJ << (stdArrayNodes[2](1)-stdArrayNodes[0](1))/detJ, (stdArrayNodes[0](1)-stdArrayNodes[1](1))/detJ,
                        (stdArrayNodes[0](0)-stdArrayNodes[2](0))/detJ, (stdArrayNodes[1](0)-stdArrayNodes[0](0))/detJ;
    }

    void calcLinInteg()
    {
    }

    void calcQuadInteg()
    {
        eigenMatQuadInteg = eigenMatMassBase*detJ;
    }


    void calcQuadIntegGrad()
    {
        eigenMatInvJdotB = eigenMatInvJ*eigenMatFormFunctionGradient;
        eigenMatQuadIntegGrad = 0.5*detJ*eigenMatInvJdotB.transpose()*eigenMatInvJdotB;
    }
};






