#include <variant>

class Line2
{
private:
    double length;

public:
    Eigen::Matrix<double, 2, 1> shapeInteg;
    Eigen::Matrix<double, 2, 2> shapeShapeInteg;
    Eigen::Matrix<double, 2, 2> gradGradIntegDirectional;
    Eigen::Matrix<double, 2, 2> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 2, 2>,2> gradPhysical;

    void setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& nodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes);
};

class Triangle3
{
private:
    double detJ;
    const Eigen::Matrix<double, 2, 3> shapeGradNodal  {{-1., 1., 0.},
                                                       {-1., 0., 1.}};

    const Eigen::Matrix<double, 3, 3> shapeShapeIntegBase {{2./24., 1./24., 1./24.},
                                                           {1./24., 2./24., 1./24.},
                                                           {1./24., 1./24., 2./24.}};
    Eigen::Matrix<double, 2, 2> invJ;
    Eigen::Matrix<double, 2, 3> shapeGradPhysical;

public:
    Eigen::Matrix<double, 3, 1> shapeInteg;
    Eigen::Matrix<double, 3, 3> shapeShapeInteg;
    Eigen::Matrix<double, 3, 3> gradGradIntegDirectional;
    Eigen::Matrix<double, 3, 3> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 3, 3>,2> gradPhysical;

    void setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes);
};

class Quadrangle4
{
private:
    static constexpr double  gaussPoints[3]   = {-std::sqrt(3.0/5.0), 0.0, std::sqrt(3.0/5.0)};
    static constexpr double  gaussWeights[9]  = {5.0/9.0*5.0/9.0, 5.0/9.0*8.0/9.0, 5.0/9.0*5.0/9.0,
                                                 8.0/9.0*5.0/9.0, 8.0/9.0*8.0/9.0, 8.0/9.0*5.0/9.0,
                                                 5.0/9.0*5.0/9.0, 5.0/9.0*8.0/9.0, 5.0/9.0*5.0/9.0};

    static constexpr std::array<std::array<double,8>,4> gradNodal = []() constexpr
    {
        std::array<std::array<double,8>,4> gradNodal{};
        double xiCoord[4]  = {-1.,1.,1.,-1.};
        double etaCoord[4] = {-1.,-1.,1.,1.};

        for (int i=0; i<4; i++)
        {
            gradNodal[i][0] = -0.25*(1-etaCoord[i]);
            gradNodal[i][1] =  0.25*(1-etaCoord[i]);
            gradNodal[i][2] =  0.25*(1+etaCoord[i]);
            gradNodal[i][3] = -0.25*(1+etaCoord[i]);

            gradNodal[i][4] = -0.25*(1-xiCoord[i]);
            gradNodal[i][5] = -0.25*(1+xiCoord[i]);
            gradNodal[i][6] =  0.25*(1+xiCoord[i]);
            gradNodal[i][7] =  0.25*(1-xiCoord[i]);
        }

        return gradNodal;
    }();
    
    std::array<double,9> detJ;
    std::array<Eigen::Matrix<double, 4, 4>,9> shapeShapePrecomputed;
    std::array<Eigen::Matrix<double, 2, 4>,9> shapeGradNodalPrecomputed;
    std::array<Eigen::Matrix<double, 2, 4>,9> shapeGradPhysicalPrecomputed;

    Eigen::Matrix<double, 2, 4> calcShapeGradNodal(double xi, double eta);

public:
    Eigen::Matrix<double, 4, 1> shapeInteg;
    Eigen::Matrix<double, 4, 4> shapeShapeInteg;
    Eigen::Matrix<double, 4, 4> gradGradIntegDirectional;
    Eigen::Matrix<double, 4, 4> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 4, 4>,2> gradPhysical;

    Quadrangle4();
    void setNodes(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 2, 1>,8>& stdArrayNodes);
};
