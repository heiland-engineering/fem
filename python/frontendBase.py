#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Oct 18 07:24:40 2023

@author: stefan
"""
import os
import sys
from pathlib import Path

import numpy as np

# Folder with the compiled executables (solvers, femplot) and the shm_module
# Python extension. Defaults to <repo>/bin; can be overridden with FEM_BIN_DIR.
BIN_DIR = Path(os.environ.get("FEM_BIN_DIR", Path(__file__).resolve().parent.parent / "bin")).resolve()

# Make shm_module importable
if str(BIN_DIR) not in sys.path:
    sys.path.insert(0, str(BIN_DIR))

class Mesh():
    
    # private attributes-------------------------------------------------------
    
    class __PhysicalNames():
        
        numPhysicalNames = [] # Number of physical groups
        dimension        = [] # Dimension of the topology of the physical group:
        physicalTag      = [] # Physical Tag is the identification number of the physical group
        name             = [] # Identification string of the physical group
        
    class __Nodes():
        
        numNodes = [] # Number of nodes
        coord    = [] # Array with the coordinates of the nodes in 3 dimensions
        
    class __InnerElements():
        
        numInnerElements = [] # Number of inner elements (triangles)
        elementTag       = [] # Number of inner elements (triangles)
        nodeTag          = [] # The index of the nodes for each triangle
        
    class __BoundaryElements():
        
        numBoundaryElements = [] # Number of boundary elements (lines)
        elementTag          = [] # The physical tag of each line element
        nodeTag             = [] # The index of the nodes included in the line element
        
    __mshFile = [] # Name of the msh file
    
    # private methods ---------------------------------------------------------
        
    def __init__(self, mshFile):
        # Konstruktor of the mesh class. Reads an msh-Files and stores all the nesessary informations inside the class attributes.
        
        self.__mshFile = mshFile
        mesh = open(mshFile,'r')  
        loop = True 
     
        while loop == True:    
            line = mesh.readline()
        
            if line[:-1] == '$PhysicalNames':

                line = mesh.readline()
                
                self.__PhysicalNames.numPhysicalNames = int(line[:-1])
                self.__PhysicalNames.dimension        = np.zeros(self.__PhysicalNames.numPhysicalNames, dtype='int')
                self.__PhysicalNames.physicalTag      = np.zeros(self.__PhysicalNames.numPhysicalNames, dtype = 'int')
                self.__PhysicalNames.name             = np.zeros(self.__PhysicalNames.numPhysicalNames, dtype='<U127')
                
                for i in range(0,self.__PhysicalNames.numPhysicalNames):
                    
                    line = mesh.readline()
                    values = line[:-1].split(' ')
                    
                    self.__PhysicalNames.dimension[i]   = int(values[0])
                    self.__PhysicalNames.physicalTag[i] = int(values[1])      
                    self.__PhysicalNames.name[i]        = values[2][1:-1]
                
            elif line[:-1] == '$Nodes':
                
                line = mesh.readline()
                
                self.__Nodes.numNodes = int(line[:-1])
                self.__Nodes.coord    = np.zeros([self.__Nodes.numNodes,3])
                
                for i in range(0,self.__Nodes.numNodes):
                    
                    line = mesh.readline()
                    values = line[:-1].split(' ')
                    
                    self.__Nodes.coord[i,:] = [float(values[1]), float(values[2]), float(values[3])]
            
            elif line[:-1] == '$Elements':
                
                loop = False
                
                                         
            elif line[:-1] == '$EndElements':
                
                    loop = False
        
    # public methods ----------------------------------------------------------
        
    def plotMesh(self):
        
        import os 
        import subprocess
        from shm_module import SharedMemoryInt
        
        folder = str(BIN_DIR) + "/"
        
        args = "cd \u0022" + folder + "\u0022 ; " + " stdbuf -oL -eL " + "./" + "femplot" + " " +  "heating_element" + " " + "\u0022" + os.getcwd() + "\u0022" + " " + self.__mshFile
        
        SharedMemoryInt.createSharedMemoryObject("RendererSharedMemory",8*6)
        
        parametersInt = np.array([1,  # plotMesh = true
                                  1,  # highlightBoundaryGroups = true
                                  0,  # plotSkalarField = false
                                  1,  # plotMeshEdges = true
                                 -1,  # timestamp for skalar field plot not needed
                                 -1]) # variable for skalar field plot not needed
        
        sharedMemoryParametersInt = SharedMemoryInt(6,"sharedMemoryParametersInt", "RendererSharedMemory")
        sharedMemoryParametersInt.write(parametersInt)
        
        subprocess.Popen(args, shell=True, stdout=subprocess.PIPE, stdin=subprocess.PIPE, stderr=subprocess.STDOUT) 
        
class PreprocessorParent():
    
    # private attributes ------------------------------------------------------
    
    __mesh                  = []    # Mesh class object which stores the information for the mesh
    __solvers               = []    # A list with the names of the available solvers
    __numOfTimeSteps        = []    # The number of time-steps needed for the specified frequency and final time.
    __frequency             = []    # frequency of the simulation
    __timeEnd               = []    # The final time when the simulation stops
    __numThreads            = 1     # The number of threads used for multiphreading implementation
    __solverTolerance       = 1e-09 # Tolerance of the solver
    __initialValues         = []    # List with values which satisfy the initial conditions.
    __domainDim             = []    # Dimension of the Domain (2D or 3D)
            
    class __BoundaryConditions():
        
        physicalTag  = [] # List with the defined physical tags of the boundaries which are saved in PreprocessorParent.mesh
        name         = [] # List of the defined names of the boundaries which are saved in PreprocessorParent.mesh
        boundaryType = [] # List which stores the boundary type as an integer for each boundary. 0 = "Dirichlet", 1 = "Neumann"
        values       = [] # List which stores the boundary condition data for each defined boundary
        
    # private Methods -----------------------------------------------------------------    
    
    def __importSolversList(self,solverList):
        # Imports a list with the names of all possible solvers for the specific problem
        
        self.__solvers = solverList
        
        
    def __setBoundConditionBase(self, physicalTag, boundaryType ,listValues, listValuesDim):
        # The base function which is used to set boundary conditions.
        
        listValuesApproved = []
            
        if self.__numOfTimeSteps == []:
            
            raise Exception('boundary condition error: please define "timeEnd" and "frequency" first')
        
        if self.__BoundaryConditions.physicalTag == []:
            
            raise Exception('boundary condition error: please import a mesh first')
            
        for i in range(0,len(listValuesDim)):
            
            # listValuesDim[i] = 0 --> listValues[i] must be skalar
            # listValuesDim[i] = 1 --> listValues[i] must be an 1-dimensional array
            # listValuesDim[i] = 2 --> listValues[i] must be an 2-dimensional array 
            
            if listValuesDim[i] == 0:
                
                if type(listValues[i]) != int and type(listValues[i]) == float:
                    
                    raise Exception('Dimension of input is wrong: skalar value expected')
                    
                listValuesApproved.append(listValues[i])
                    
            elif listValuesDim[i] == 1:
                
                if type(listValues[i]) == int or type(listValues[i]) == float:
                    
                    listValuesApproved.append([listValues[i]]*self.__numOfTimeSteps)
                    
                else:
                    
                    if self.__numOfTimeSteps == len(listValues[i]):
                        
                        listValuesApproved.append(listValues[i])
                        
                    else:
                        
                        raise Exception('boundary condition error: the length of the boundary values must be equal to "numOfTimeSteps"')
                
            elif listValuesDim[i] == 2:
                
                pass

                    
        if type(physicalTag) == str:
                        
            if physicalTag not in self.__BoundaryConditions.name:
                
                raise Exception('boundary condition error: the physical Tag does not exist')
                            
            index = self.__BoundaryConditions.name.index(physicalTag)            
                        
        elif type(physicalTag) == int:
            
            if physicalTag not in self.__BoundaryConditions.physicalTag:
                
                raise Exception('boundary condition error: the physical Tag does not exist')
                        
            index = self.__BoundaryConditions.physicalTag.index(physicalTag)
                    
        self.__BoundaryConditions.values[index] = listValuesApproved              
        self.__BoundaryConditions.boundaryType[index] = boundaryType
        
                    
    def __setInitialConditionBase(self,values):
        # Base function to implement initial conditions
        
        if self.__mesh  == []:
            
            raise Exception('initial condition error: please import a mesh first')
            
        valuesApproved = []
            
        for i in range(0,len(values)):
        
            if type(values[i]) == int or type(values[i]) == float:
                    
                valuesApproved.append([values[i]]*self.__mesh._Mesh__Nodes.numNodes)
                    
            else:
                    
                if self.__mesh._Mesh__Nodes.numNodes == len(values[i]):
                        
                    valuesApproved.append(values[i])
                        
                else:
                        
                    raise Exception('initial condition error: the number of values must be equal to the number of Nodes')         
                
            self.__initialValues = valuesApproved
            
    def __startSolverSubprocess(self,commandLineArgs):
        
        import subprocess
        
        process = subprocess.Popen(commandLineArgs, shell=True, stdout=subprocess.PIPE, stdin=subprocess.PIPE, stderr=subprocess.STDOUT)
        
        while process.poll() is None:
            
            nextline = process.stdout.readline()
            
            if nextline == '':
                
                continue
            
            print(nextline.strip().decode('ascii'))
            
            if nextline.strip().decode('ascii')=="100%":
                
                break
            
    # public methods ----------------------------------------------------------
        
    def setFrequency(self, frequency):
        # Set the simulation frequency.
        self.__frequency = frequency
        
        if self.__timeEnd != []:
            
            self.__numOfTimeSteps = int(self.__timeEnd*self.__frequency)+1
            
        
    def setTimeEnd(self, timeEnd):
        # Set the end time of the simulation.
        self.__timeEnd = timeEnd
        
        if self.__frequency != []:
            
            self.__numOfTimeSteps = int(self.__timeEnd*self.__frequency)+1
            
            
    def setNumThreads(self, numThreads):
        # Set the number of threads used for multiphreading.
        self.__numThreads = numThreads
        
        
    def setSolverTolerance(self, solverTolerance):
        # Optional function. Sets the tolerance of the solver. If not called the tolerance is set to 1e-09.
        self.__solverTolerance = solverTolerance
        
            
    def linkMesh(self,mshFile):
        # Links a mesh object to the Preprocessor
        
        self.__mesh = Mesh(mshFile)
        self.__mshFile = mshFile
        
        self.__domainDim = np.max(self.__mesh._Mesh__PhysicalNames.dimension)
        
        for i in range(0,self.__mesh._Mesh__PhysicalNames.numPhysicalNames):
            
            if self.__mesh._Mesh__PhysicalNames.dimension[i] < self.__domainDim:
                
                self.__BoundaryConditions.physicalTag.append(self.__mesh._Mesh__PhysicalNames.physicalTag[i])
                self.__BoundaryConditions.name.append(self.__mesh._Mesh__PhysicalNames.name[i])
                self.__BoundaryConditions.values.append([])
                self.__BoundaryConditions.boundaryType.append([])
                
            
    def plotMesh(self, showGridlines = False):
        
        import os 
        import subprocess
        from shm_module import SharedMemoryInt
        
        folder = str(BIN_DIR) + "/"
        
        args = "cd \u0022" + folder + "\u0022 ; " + " stdbuf -oL -eL " + "./" + "femplot" + " " +  "NOOUTPUT" " " + "\u0022" + os.getcwd() + "\u0022" + " " + self.__mshFile


        SharedMemoryInt.createSharedMemoryObject("RendererSharedMemory",8*8)

        parametersInt = np.array([1,  # isBoundaryElementPlot 
                                  1,  # isBoundaryGroupPlot
                                  0,  # isUpdatedLagrangePlot
                                  int(showGridlines),  # hasMeshEdges
                                 -1,  # timestamp
                                 -1 ,  # skalarFieldVariable
                                  0 ,
                                  0]) # fps
        
        sharedMemoryParametersInt = SharedMemoryInt(8,"sharedMemoryParametersInt", "RendererSharedMemory")
        sharedMemoryParametersInt.write(parametersInt)
        
        subprocess.Popen(args, shell=True, stdout=subprocess.PIPE, stdin=subprocess.PIPE, stderr=subprocess.STDOUT)


                
    def getNumNodes(self):
        # Returns an integer with the number of nodes
        
        if self.__mesh == []:
            
            raise Exception('Cannot read the number of nodes: please import a mesh first')
        
        return self.__mesh._Mesh__Nodes.numNodes
    
    def getNumTimeSteps(self):
        # Returns an integer with the number of time-steps
        
        
        if self.__numOfTimeSteps == []:
            
            raise Exception('Cannot read the number of time-steps: please define frequency and the simulation end time first')
            
        return self.__numOfTimeSteps
                
                
    def setSolver(self,solverPath):
        # This function sets the solver that should be used. Either the name of
        # a solver in BIN_DIR (e.g. "solverLinearHeatConduction2d") or a path to
        # a solver executable.
        
        solverName = solverPath.split("/")[-1]
        
        if solverName in self.__solvers:
            
            if "/" not in solverPath:
                solverPath = str(BIN_DIR / solverName)
            
            self.__solver = solverPath
            
        else:
            
            raise Exception('Solver is not in Database')

        
class PostprocessorParent():
    
    # private attributes ------------------------------------------------------
    
    __outputFile = [] # The name of the existing project the Postprocessor should analyse.
    __sizeDouble  = [] # The size of a variable from type double in bytes
    __numVars     = [] # The number of variables saved in the output file
    __N           = [] # The number of Nodes
    __K           = [] # The numver of time-steps
    __frequency   = [] # The simulation frequency from the output file 
    __valMaxMin   = [] # The minimum and maximum values for each variable saved in the output file
    __mesh        = [] # The Mesh class object which corresponds to the output data
    __domainDim   = [] # Dimension of the Domain (2D or 3D)
    
    # private methods ---------------------------------------------------------
             
    def __init__(self, outputFile):
        # Konstructor of the PostprocessorParent class. Reads the simulation output file specified 
        # in the parameter and saves the data in the corresponding arrays.
        
        self.__outputFile = outputFile
        self.__sizeDouble = np.array([],dtype=float).itemsize

        output = open(outputFile, "rb")
        self.__numVars = int(np.fromfile(output, dtype=float, count=1, offset=0)[0]);
        self.__valMaxMin = np.zeros(self.__numVars*2)
        self.__N = int(np.fromfile(output, dtype=float, count=1, offset=0)[0]);
        self.__K = int(np.fromfile(output, dtype=float, count=1, offset=0)[0]);
        self.__frequency = np.fromfile(output, dtype=float, count=1, offset=0)[0]
        
        for i in range(0,self.__numVars*2):
            
            if i == 0:
                
                self.__valMaxMin[i] = np.fromfile(output, dtype=float, count=1, offset=self.__N*self.__K*self.__sizeDouble*self.__numVars)[0]
                
            else:
                
                self.__valMaxMin[i] = np.fromfile(output, dtype=float, count=1, offset=0)[0]
        
        output.close()
        
    def __plotResultsBase(self, titleID, tVal=-1, variable=1, fps=10, isUpdatedLagrangePlot=0, showGridlines = False):
        
        import os 
        import subprocess
        from shm_module import SharedMemoryInt
        
        folder = str(BIN_DIR) + "/"
        
        args = "cd \u0022" + folder + "\u0022 ; " + " stdbuf -oL -eL " + "./" + "femplot" + " " + self.__outputFile + " " + "\u0022" + os.getcwd() + "\u0022" + " " + self.__mshFile
        
        timestamp = -1
        
        if tVal >= 0:
            timestamp = round(tVal*self.__frequency)
            
        
        SharedMemoryInt.createSharedMemoryObject("RendererSharedMemory",8*8)
                
        parametersInt = np.array([0,  # isBoundaryElementPlot 
                                  0,  # isBoundaryGroupPlot
                                  isUpdatedLagrangePlot,  # isUpdatedLagrangePlot
                                  int(showGridlines),  # hasMeshEdges
                                  timestamp,  # timestamp
                                  variable,  # skalarFieldVariable
                                  fps,       # fps
                                  titleID])  
        
        sharedMemoryParametersInt = SharedMemoryInt(8,"sharedMemoryParametersInt", "RendererSharedMemory")
        sharedMemoryParametersInt.write(parametersInt)
        
        #subprocess.Popen(args, shell=True, stdout=subprocess.PIPE, stdin=subprocess.PIPE, stderr=subprocess.STDOUT)

        subprocess.Popen(args, shell=True, stdout=subprocess.PIPE, stdin=subprocess.PIPE, stderr=subprocess.STDOUT)            
                
        
    # public methods ----------------------------------------------------------
            
    def linkMesh(self,mshFile):
        # Links a mesh object to the Postprocessor. 
        # The number of nodes from the simulation output file must be equal to the number of nodes of the imported mesh.
        self.__mshFile = mshFile

        mesh = Mesh(mshFile)
        self.__domainDim = np.max(mesh._Mesh__PhysicalNames.dimension)
        