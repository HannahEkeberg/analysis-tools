import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import splev, splrep
# from tools import *

class Empire_Tools:
    def interpolate(self, x, y, Emin, Elimit=None, zeroPadding=False):
        print("EMPIRE 1")
        print(Emin)
        if Elimit==None:
            Elimit=200
        if Emin == None:
            Emin=1
        if zeroPadding:
            x, y = self.zeroPadding(x,y, Emin)
        tck = splrep(x, y, s=0)
        x_new = np.linspace(Emin, Elimit, 1000)
        y_new = splev(x_new, tck, der=0, ext=1)   # ext=1 gir 0 utenfor dataene
        y_new = np.clip(y_new, 0, None)
        
        return x_new, y_new
    
    def zeroPadding(self, x, y, xmin):
        xmin = 10
        print("EMPIRE 2")
        print(xmin)
        print(y)
        y = y.copy()
        y[x < xmin] = 0
        print(y)
        return x, y
    # def zeroPadding(self, x, y):
    #     if x[0]!= 0:
    #         zero_padding = np.linspace(0,x[0]-0.5,10)
    #     zeros_y = np.zeros((len(zero_padding)))
    #     x = np.concatenate((zero_padding, x))
    #     y = np.concatenate((zeros_y, y))
    #     return x, y
    
    def setThreshold(self, x, y, threshold):
        for i in range(len(x)):
            if x[i] < threshold: 
                y[i] = 0
        return x,y


class Empire:

    def __init__(self, target, empireFilePath):
        # target = {"Ir191": 0.373, "Ir193": 0.627}
        self.target = target
        self.empireFilePath = empireFilePath

    def empireData(self, productZ, productA, reaction, isomerState = None, threshold=None):
        #reaction =
        #  'Fe_51Cr'
        # print(self.target)
        targetFoil = list(self.target.keys())[0][0:2]
        # print(targetFoil)
        filePath = self.empireFilePath + targetFoil + '/'
        E = []; Cs = []
        if isomerState:
            productA = productA + self.empireIsomerState(isomerState)
        for t in self.target.keys():
            data = self.retrieveDataFromEmpireFile(filePath, t, productZ, productA, reaction)
            E.append(data[0])
            Cs.append(data[1])
        CsSummed = sum(Cs)
        E = next(item for item in E if item is not None) # Use first not None energy for reaction files
        E, Cs = Empire_Tools().interpolate(E, CsSummed, Emin=threshold, Elimit=80)
        # return E, CsSummed
        return E, Cs

    def plotEmpire(
        self,
        productZ,
        productA,
        reaction,
        isomerState = None,
        independent = True,
        feeding = None,
        parentIsomerState = None,
        branchingRatio = None,
        reactionParent = None,
        threshold = None
        ):
        E, Cs = self.empireData(productZ, productA, reaction, isomerState, threshold)
        if feeding:
            Cs_parent = self.correctForFeeding(feeding, productZ, productA, parentIsomerState, reactionParent, branchingRatio)[1]
            Cs = Cs + Cs_parent
        plt.plot(E, Cs, label='EMPIRE-3.2.3', linestyle='--', color='red', linewidth=0.7)

    def correctForFeeding(self, feeding, productZ, productA, parentIsomerState, reactionParent, branchingRatio):
        if (feeding  == 'beta+'):
            parentZ = str(int(productZ)+1); parentA = productA
        elif (feeding == 'beta-'):
            parentZ = str(int(productZ)-1); parentA = productA
        elif feeding == 'isomer':
            parentZ = productZ; parentA = productA
        else:
            raise Exception("Feeding invalid: " + feeding)
        E, Cs_parent = self.empireData(parentZ, parentA, reactionParent, parentIsomerState)
        return E, Cs_parent*branchingRatio

    def retrieveDataFromEmpireFile(self, filepath, target, productZ, productA, reaction):
        targetIsotopeNumber = target[2:]; targetFoil = target[:2]
        print(targetIsotopeNumber)
        print(reaction)
        product = self.getProductFromReaction(reaction) # feks Co, Pt, V
        print("**** " + product)
        empireFile = (filepath + targetIsotopeNumber + targetFoil + '/plots/'
            + productZ + '-' + product + '-' + productA + '_empire.txt')
        print(empireFile)
        if os.path.isfile(empireFile):
            Cs = np.genfromtxt(empireFile, delimiter='\t', usecols=[1])
            E = np.genfromtxt(empireFile, delimiter='\t', usecols=[0])
        else:
            print("No empire file for:" + target + ' --> ' + reaction)
            print(empireFile)
            Cs = 0; E = None
        abundance = self.target[target]
        return E, Cs*abundance

    def empireIsomerState(self, isomerState):
        if isomerState == 'm':
            isomerState =  'M'
        if isomerState == 'm2':
            isomerState =  'M2'
        elif isomerState == 'g':
            isomerState = 'G'
        elif isomerState == 'm1+g':
            isomerState = ''
        return isomerState

    def getProductFromReaction(self, reaction):
        i = len(reaction)
        while i > 0 and reaction[i-1].isalpha():
            i -= 1
        return reaction[i:]
        # return reaction.lstrip('0123456789')
    

        # product = reaction[-2:] # If product is two letters
        # for i in range(1,9):
        #     if reaction[-2]==i:
        #         # If product is single letter.
        #         # For instance 48V --> reaction[-2:] = 8V instead of just V
        #         product = reaction[-1]
        # return product


# empireFilePath = os.getcwd() + '/../EMPIRE/'
# empire = Empire({"Ir191": 0.373, "Ir193": 0.627}, empireFilePath)
# empire.plotEmpire('77', '188', 'Ir_188Ir', isomerState = 'm1+g',
# independent = False,
# feeding = 'beta+',
# branchingRatio = 1.0,
# reactionParent = 'Ir_188Pt',
# parentIsomerState = None)

# empire.plotEmpire('78', '193', 'Ir_193Pt', isomerState = None,
# independent = False,
# feeding = 'isomer',
# branchingRatio = 1.0,
# reactionParent = 'Ir_193mPt',
# parentIsomerState = 'm')

# empire.plotEmpire('78', '193', 'Ir_193mPt', isomerState = 'm',
# independent = True,
# feeding = None,
# branchingRatio = None,
# reactionParent = None,
# parentIsomerState = None)
# plt.show()
