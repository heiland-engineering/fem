#include <limits> // for infinity

class OutputFileWriter
{
private:
    std::ofstream outputStreamer;
    const std::size_t sizeDouble = sizeof(double);
    int percentage = 10;
    int numOfVariables;
    int numOfNodes;
    int numOfTimeSteps;
    Eigen::Array<double, -1, 1> eigenVecValuesMinMax;
    Eigen::Array<double, -1, 1> eigenVecValuesMinMaxTemporary;

public:
    // Methods
    OutputFileWriter(std::string outputPath);
    void writeSimulationParameters(const int& numOfVariables, const int& numOfNodes, const int& numOfTimeSteps, const double& frequency);
    void writeToOutputFile(int k, const Eigen::Array<double, -1, 1>& eigenArrayOutput);
    void closeOutputFile();
};

OutputFileWriter::OutputFileWriter(std::string outputPath)
{
    outputStreamer.open(outputPath, std::ios::binary); // open the file in binary mode
    printf("0%%\n");
}

void OutputFileWriter::writeSimulationParameters(const int& numOfVariables, const int& numOfNodes, const int& numOfTimeSteps, const double& frequency)
{
    this->numOfVariables          = numOfVariables;
    this->numOfNodes              = numOfNodes;
    this->numOfTimeSteps          = numOfTimeSteps;
    eigenVecValuesMinMax.resize(numOfVariables*2);
    for (int i=0; i<2*numOfVariables; i++)
    {
        if (i<numOfVariables) // Maximum
        {
            eigenVecValuesMinMax(i) = -std::numeric_limits<double>::infinity();

        }
        else // minimum
        {
            eigenVecValuesMinMax(i) = std::numeric_limits<double>::infinity();

        }
    }
    eigenVecValuesMinMaxTemporary = Eigen::Array<double, -1, 1>::Zero(numOfVariables*2);

    double doubleNumOfVariables = static_cast<double>(numOfVariables);
    double doubleNumOfNodes     = static_cast<double>(numOfNodes);
    double doubleNumOfTimeSteps = static_cast<double>(numOfTimeSteps);

    outputStreamer.write(reinterpret_cast<char*>(&doubleNumOfVariables),sizeDouble);
    outputStreamer.write(reinterpret_cast<char*>(&doubleNumOfNodes),sizeDouble);
    outputStreamer.write(reinterpret_cast<char*>(&doubleNumOfTimeSteps),sizeDouble);
    outputStreamer.write(reinterpret_cast<const char*>(&frequency),sizeDouble);
}

void OutputFileWriter::writeToOutputFile(int k, const Eigen::Array<double, -1, 1>& eigenArrayOutput)
{
    for (int i=0; i<numOfNodes*numOfVariables; i++)
    {
        outputStreamer.write(reinterpret_cast<const char*>(&eigenArrayOutput(i)),sizeDouble);
    }

    if ((k*100)/(numOfTimeSteps-1) == percentage)
    {
        printf("%d", percentage);
        printf("%%\n");
        percentage += 10;
    }
    // Update Min-Max Values
    #pragma omp parallel for
    for (int i=0; i<2*numOfVariables; i++)
    {
        if (i<numOfVariables)
        {
            eigenVecValuesMinMaxTemporary(i) = eigenArrayOutput(Eigen::seqN(i*numOfNodes,numOfNodes)).maxCoeff();

            if (eigenVecValuesMinMaxTemporary(i)> eigenVecValuesMinMax(i))
            {
                eigenVecValuesMinMax(i) = eigenVecValuesMinMaxTemporary(i);
            }
        }
        else
        {
            eigenVecValuesMinMaxTemporary(i) = eigenArrayOutput(Eigen::seqN((i-numOfVariables)*numOfNodes,numOfNodes)).minCoeff();

            if (eigenVecValuesMinMaxTemporary(i) < eigenVecValuesMinMax(i))
            {
                eigenVecValuesMinMax(i) = eigenVecValuesMinMaxTemporary(i);
            }
        }
    }
}

void OutputFileWriter::closeOutputFile()
{
    for (int i=0; i<2*numOfVariables; i++)
    {
        outputStreamer.write(reinterpret_cast<char*>(&eigenVecValuesMinMax(i)),sizeDouble);
    }
    outputStreamer.close();
}
