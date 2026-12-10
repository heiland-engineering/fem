#ifndef MESH_H_INCLUDED
#define MESH_H_INCLUDED

#include <string>     // for string objects
#include <vector>     // for std::vector object
#include <fstream>    // input output stream to operate on files
#include <set>        // for set operations
#include "Eigen/Core" // Eigen Core Module for Eigen::Matrix and Eigen::Array Objects

struct structPhysicalTag
{
    int dimension;
    int id;
    std::string name;
};


struct structElement
{
    int id;
    int type;
    int nodeSetCount;
    std::vector<int> nodeSet;
};


class Mesh
{
public:
    // Attributes
    int numOfBoundaries;
    int numOfNodes;
    int numOfBoundaryNodes = 0;
    int numOfElements;
    int numOfBoundaryElements = 0;
    int dimension = 3;
    std::vector<std::array<double,3>> nodeCoordinates;
    std::vector<structPhysicalTag> physicalTags;
    std::vector<structElement> elements;

    // Methods
    Mesh(std::string filePath);
};

Mesh::Mesh(std::string filePath)
{
    std::string currentLine;
    std::ifstream reader(filePath);

    while (std::getline(reader, currentLine))
    {
        if (currentLine.substr(0,currentLine.size()) == "$PhysicalNames")
        {
            getline(reader, currentLine);
            numOfBoundaries = stoi(currentLine)-1;
            physicalTags.resize(numOfBoundaries+1);
            for (int i=0; i<numOfBoundaries+1; i++)
            {
                getline(reader, currentLine,' ');
                physicalTags[i].dimension = stoi(currentLine);
                getline(reader, currentLine,' ');
                physicalTags[i].id = stoi(currentLine);
                getline(reader, currentLine,'\n');
                physicalTags[i].name = currentLine;
            }
        }
        else if (currentLine.substr(0,currentLine.size()) == "$Nodes")
        {
            getline(reader, currentLine);
            numOfNodes = stoi(currentLine);
            nodeCoordinates.resize(numOfNodes);
            for (int i=0; i<numOfNodes; i++)
            {
                getline(reader, currentLine,' ');
                getline(reader, currentLine,' ');
                nodeCoordinates[i][0] = stod(currentLine);
                getline(reader, currentLine,' ');
                nodeCoordinates[i][1] = stod(currentLine);
                getline(reader, currentLine);
                nodeCoordinates[i][2] = stod(currentLine);
            }
        }
        else if (currentLine.substr(0,currentLine.size()) == "$Elements")
        {
            getline(reader, currentLine);
            numOfElements = stoi(currentLine);
            elements.resize(numOfElements);
            for (int i=0; i<numOfElements; i++)
            {
                std::getline(reader, currentLine,' '); // element id

                std::getline(reader, currentLine,' '); // element type
                elements[i].type = stoi(currentLine);
                std::getline(reader, currentLine,' '); // ???
                std::getline(reader, currentLine,' '); // element boundary id
                elements[i].id = stoi(currentLine);
                std::getline(reader, currentLine,' ');
                switch(elements[i].type)
                {
                    case 1: // 2-node line
                        elements[i].nodeSet.resize(2);
                        elements[i].nodeSetCount = 2;
                        elements[i].type = 0;
                        break;
                    case 2: // 3-node triangle
                        elements[i].nodeSet.resize(3);
                        elements[i].nodeSetCount = 3;
                        elements[i].type = 1;
                        break;
                    case 3: // 4-node quadrangle
                        elements[i].nodeSet.resize(4);
                        elements[i].nodeSetCount = 4;
                        elements[i].type = 2;
                        break;
                    case 4: // 4-node tetrahedron
                        elements[i].nodeSet.resize(4);
                        elements[i].nodeSetCount = 4;
                        elements[i].type = 3;
                        break;
                    case 5: // 8-node hexahedron
                        elements[i].nodeSet.resize(8);
                        elements[i].nodeSetCount = 8;
                        elements[i].type = 4;
                        break;
                }

                for (int j=0; j<elements[i].nodeSetCount-1; j++)
                {
                    std::getline(reader, currentLine,' ');
                    elements[i].nodeSet[j] = stoi(currentLine)-1;
                }
                std::getline(reader, currentLine,'\n');
                elements[i].nodeSet[elements[i].nodeSetCount-1] = stoi(currentLine)-1;
            }
        }
    }
    // Calculate the number of boundary nodes and the number of boundary elements

    std::set<int> setBoundaryElements = {1,2}; // 3d boundary elements

    Eigen::Array<int, -1, 1> eigenArrayIsBoundaryNode = Eigen::Array<int, -1, 1>::Zero(numOfNodes);

    if (setBoundaryElements.contains(elements[0].type) == false)
    {
        setBoundaryElements = {0}; // mesh must be a 2d mesh
        dimension = 2;
    }

    for (int i = 0; i<numOfElements; i++)
    {
        if (setBoundaryElements.contains(elements[i].type) == false)
        {
            break;
        }
        for (int j=0; j<elements[i].nodeSetCount; j++)
        {
            eigenArrayIsBoundaryNode(elements[i].nodeSet[j]) = 1;
        }
        numOfBoundaryElements++;
    }
    numOfBoundaryNodes = eigenArrayIsBoundaryNode.sum();
}
#endif // MESH_H_INCLUDED
