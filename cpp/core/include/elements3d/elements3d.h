#include <variant>
#include <Eigen/Geometry>


// ---- Line2 Element ----
class Line2
{
public:
    Eigen::Matrix<double, 2, 1> shapeInteg;
    Eigen::Matrix<double, 2, 2> shapeShapeInteg;
    Eigen::Matrix<double, 2, 2> gradGradIntegDirectional;
    Eigen::Matrix<double, 2, 2> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 2, 2>,3> gradPhysical;

    void setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
};

// ---- Triangle3 Element ----
class Triangle3
{
private:
    double faceArea;
    const Eigen::Matrix<double, 3, 3> eigenMatMassBase {{2./12., 1./12., 1./12.},
                                                        {1./12., 2./12., 1./12.},
                                                        {1./12., 1./12., 2./12.}};
public:
    Eigen::Matrix<double, 3, 1> shapeInteg;
    Eigen::Matrix<double, 3, 3> shapeShapeInteg;
    Eigen::Matrix<double, 3, 3> gradGradIntegDirectional;
    Eigen::Matrix<double, 3, 3> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 3, 3>,3> gradPhysical;

    void setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& stdArrayNodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
};

// ---- Quadrangle4 Element ----
class Quadrangle4
{
private:
    static constexpr double  gaussPoints[3]   = {-std::sqrt(1.0/3.0), std::sqrt(1.0/3.0)};

    std::array<double,4> Js; // surface Jacobian
    std::array<Eigen::Matrix<double, 1, 4>,4> stdArrayShapeFunctions;
    std::array<Eigen::Matrix<double, 2, 4>,4> stdArrayShapeFunctionsGradient;
    std::array<Eigen::Matrix<double, 4, 4>,4> stdArrayShapeFunctionsOuterProduct;

public:
    Eigen::Matrix<double, 4, 1> shapeInteg;
    Eigen::Matrix<double, 4, 4> shapeShapeInteg;
    Eigen::Matrix<double, 4, 4> gradGradIntegDirectional;
    Eigen::Matrix<double, 4, 4> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 4, 4>,3> gradPhysical;

    Quadrangle4();
    void setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& stdArrayNodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
};

// ---- Tetrahedron4 Element ----
class Tetrahedron4
{
private:
    double detJ;

    const Eigen::Matrix<double, 3, 4> shapeGradNodal  {{-1., 1., 0., 0.},
                                                       {-1., 0., 1., 0.},
                                                       {-1., 0., 0., 1.}};

    const Eigen::Matrix<double, 4, 4> eigenMatMassBase {{2./120., 1./120., 1./120., 1./120.},
                                                        {1./120., 2./120., 1./120., 1./120},
                                                        {1./120., 1./120., 2./120., 1./120},
                                                        {1./120., 1./120., 1./120., 2./120}};

    Eigen::Matrix<double, 3, 3> matJ;
    Eigen::Matrix<double, 3, 3> invJ;
    Eigen::Matrix<double, 3, 4> shapeGradPhysical;

public:
    Eigen::Matrix<double, 4, 1> shapeInteg;
    Eigen::Matrix<double, 4, 4> shapeShapeInteg;
    Eigen::Matrix<double, 4, 4> gradGradIntegDirectional;
    Eigen::Matrix<double, 4, 4> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 4, 4>,3> gradPhysical;

    void setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
};

// ---- Hexaedron8 Element ----
class Hexahedron8
{
private:
    static constexpr double  gaussPoints[3]   = {-std::sqrt(3.0/5.0), 0.0, std::sqrt(3.0/5.0)};
    static constexpr std::array<double,27> gaussWeights = []() constexpr
    {
        std::array<double,3> gaussWeights1D{5.0/9.0, 8.0/9.0, 5.0/9.0};
        std::array<double,27> w{};
        int index = 0;

        for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 3; ++k)
        {
            w[index++] = gaussWeights1D[i] * gaussWeights1D[j] * gaussWeights1D[k];
        }
        return w;
    }();

    static constexpr std::array<std::array<double,24>,8> gradNodal = []() constexpr
    {
        std::array<std::array<double,24>,8> gradNodal{};
        double xiCoord[8]   = {-1., 1., 1.,-1.,-1., 1.,1.,-1.};
        double etaCoord[8]  = {-1.,-1., 1., 1.,-1.,-1.,1., 1.};
        double zetaCoord[8] = {-1.,-1.,-1.,-1., 1., 1.,1., 1.};

        for (int i=0; i<8; i++)
        {
            gradNodal[i][0]  = -0.125*(1-etaCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][1]  =  0.125*(1-etaCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][2]  =  0.125*(1+etaCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][3]  = -0.125*(1+etaCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][4]  = -0.125*(1-etaCoord[i])*(1+zetaCoord[i]);
            gradNodal[i][5]  =  0.125*(1-etaCoord[i])*(1+zetaCoord[i]); 
            gradNodal[i][6]  =  0.125*(1+etaCoord[i])*(1+zetaCoord[i]);
            gradNodal[i][7]  = -0.125*(1+etaCoord[i])*(1+zetaCoord[i]);

            gradNodal[i][8]  = -0.125*(1-xiCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][9]  = -0.125*(1+xiCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][10] =  0.125*(1+xiCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][11] =  0.125*(1-xiCoord[i])*(1-zetaCoord[i]);
            gradNodal[i][12] = -0.125*(1-xiCoord[i])*(1+zetaCoord[i]);
            gradNodal[i][13] = -0.125*(1+xiCoord[i])*(1+zetaCoord[i]);
            gradNodal[i][14] =  0.125*(1+xiCoord[i])*(1+zetaCoord[i]);
            gradNodal[i][15] =  0.125*(1-xiCoord[i])*(1+zetaCoord[i]);

            gradNodal[i][16] = -0.125*(1-xiCoord[i])*(1-etaCoord[i]);
            gradNodal[i][17] = -0.125*(1+xiCoord[i])*(1-etaCoord[i]);
            gradNodal[i][18] = -0.125*(1+xiCoord[i])*(1+etaCoord[i]);
            gradNodal[i][19] = -0.125*(1-xiCoord[i])*(1+etaCoord[i]);
            gradNodal[i][20] =  0.125*(1-xiCoord[i])*(1-etaCoord[i]);
            gradNodal[i][21] =  0.125*(1+xiCoord[i])*(1-etaCoord[i]);
            gradNodal[i][22] =  0.125*(1+xiCoord[i])*(1+etaCoord[i]);
            gradNodal[i][23] =  0.125*(1-xiCoord[i])*(1+etaCoord[i]);
        }

        return gradNodal;
    }();

    std::array<double,27> detJ;
    std::array<Eigen::Matrix<double, 8, 8>,27> shapeShapePrecomputed;
    std::array<Eigen::Matrix<double, 3, 8>,27> shapeGradNodalPrecomputed;
    std::array<Eigen::Matrix<double, 3, 8>,27> shapeGradPhysicalPrecomputed;

    Eigen::Matrix<double, 3, 8> calcShapeGradNodal(double xi, double eta, double zeta);

public:
    Eigen::Matrix<double, 8, 1> shapeInteg;
    Eigen::Matrix<double, 8, 8> shapeShapeInteg;
    Eigen::Matrix<double, 8, 8> gradGradIntegDirectional;
    Eigen::Matrix<double, 8, 8> gradGradIntegLaplace;
    std::array<Eigen::Matrix<double, 8, 8>,3> gradPhysical;

    Hexahedron8();
    void setNodes(const std::array<Eigen::Matrix<double, 3, 1>,8>& stdArrayNodes);
    void calcShapeInteg();
    void calcShapeShapeInteg();
    void calcGradGradIntegDirectional(int alpha, int beta);
    void calcGradGradIntegLaplace();
    void calcGradPhysical(const std::array<Eigen::Matrix<double, 3, 1>,8>& nodes);
};
