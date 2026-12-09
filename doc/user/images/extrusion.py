# -*- coding: utf-8 -*-

###
### This script is intended to be launched in a new SALOME study
###

import os
from salome.kernel import salome

salome.salome_init()
theStudy = salome.myStudy

from salome.kernel import iparameters

ipar = iparameters.IParameters(
    salome.myStudy.GetCommonParameters("Interface Applicative", 1), True
)

# Set up visual properties:
ipar.setProperty("AP_ACTIVE_VIEW", "VTKViewer_0_0")
ipar.setProperty(
    "AP_WORKSTACK_INFO",
    "0000000100000000000000020100000001000003a0000000040000000100000001000000080000001a00560054004b005600690065007700650072005f0030005f00300000000102",
)
ipar.setProperty("AP_ACTIVE_MODULE", "Mesh")
ipar.setProperty("AP_SAVEPOINT_NAME", "GUI state: 2")
# Set up lists:
# fill list AP_VIEWERS_LIST
ipar.append("AP_VIEWERS_LIST", "VTKViewer_1")
# fill list VTKViewer_1
ipar.append("VTKViewer_1", "VTK scene:2 - viewer:1")
ipar.append(
    "VTKViewer_1",
    """<?xml version="1.0"?>
<ViewState>
    <Position X="-11.2939" Y="-37.8054" Z="13.0229"/>
    <FocalPoint X="3.52986" Y="0.901624" Z="2.04364"/>
    <ViewUp X="0.043222" Y="0.257277" Z="0.965371"/>
    <ViewScale Parallel="6.42314" X="1" Y="1" Z="1"/>
    <DisplayCubeAxis Show="0"/>
    <GraduatedAxis Axis="X">
        <Title isVisible="1" Text="X" Font="0" Bold="0" Italic="0" Shadow="0">
            <Color R="1" G="0" B="0"/>
        </Title>
        <Labels isVisible="1" Number="3" Offset="2" Font="0" Bold="0" Italic="0" Shadow="0">
            <Color R="1" G="0" B="0"/>
        </Labels>
        <TickMarks isVisible="1" Length="5"/>
    </GraduatedAxis>
    <GraduatedAxis Axis="Y">
        <Title isVisible="1" Text="Y" Font="0" Bold="0" Italic="0" Shadow="0">
            <Color R="0" G="1" B="0"/>
        </Title>
        <Labels isVisible="1" Number="3" Offset="2" Font="0" Bold="0" Italic="0" Shadow="0">
            <Color R="0" G="1" B="0"/>
        </Labels>
        <TickMarks isVisible="1" Length="5"/>
    </GraduatedAxis>
    <GraduatedAxis Axis="Z">
        <Title isVisible="1" Text="Z" Font="0" Bold="0" Italic="0" Shadow="0">
            <Color R="0" G="0" B="1"/>
        </Title>
        <Labels isVisible="1" Number="3" Offset="2" Font="0" Bold="0" Italic="0" Shadow="0">
            <Color R="0" G="0" B="1"/>
        </Labels>
        <TickMarks isVisible="1" Length="5"/>
    </GraduatedAxis>
    <Trihedron isShown="0" Size="100"/>
    <Background Value="bt=1;fn=;tm=0;ts=false;c1=#ffffff;c2=#000000;gt=-1;gr="/>
</ViewState>
""",
)
# fill list AP_MODULES_LIST
ipar.append("AP_MODULES_LIST", "Mesh")

import sys

if sys.platform in ("win32", "darwin"):
    from MEDCouplingCompat import *
else:
    from MEDCoupling import *

coordsArr = DataArrayDouble(range(3))
mesh1 = MEDCouplingCMesh("mesh")
mesh1.setCoords(coordsArr, coordsArr, coordsArr[:1])
mesh1 = mesh1.buildUnstructured()

from MEDLoader import WriteMesh

WriteMesh("mesh1.med", mesh1, True)

import math

r = 3.0
nb = 10
a = 5.0
coords = []
for i in range(nb):
    x = r * math.cos(math.radians(i * a)) - r
    z = r * math.sin(math.radians(i * a))
    coords.extend([x, 0, z])

m2 = MEDCouplingCurveLinearMesh("myCurveLinearMesh")
m2.setNodeGridStructure([1, nb])
coo = DataArrayDouble(coords, nb, 3)
m2.setCoords(coo)
m2 = m2.buildUnstructured()

WriteMesh("part.med", m2, True)

m3 = mesh1.buildExtrudedMesh(m2, 0)
WriteMesh("mesh2.med", m3, True)

m3 = mesh1.buildExtrudedMesh(m2, 1)
WriteMesh("mesh3.med", m3, True)

###
### SMESH component
###

from salome.kernel import SMESH, SALOMEDS
from salome.smesh import smeshBuilder

smesh = smeshBuilder.New(salome.myStudy)
([mesh_1], status) = smesh.CreateMeshesFromMED(r"mesh1.med")
([mesh_2], status) = smesh.CreateMeshesFromMED(r"part.med")
([mesh_3], status) = smesh.CreateMeshesFromMED(r"mesh2.med")
([mesh_4], status) = smesh.CreateMeshesFromMED(r"mesh3.med")

mesh_3.TranslateObject(mesh_3, [2.5, 0, 0], False)
mesh_4.TranslateObject(mesh_4, [5, 0, 0], False)

### Store presentation parameters of displayed objects
from salome.kernel import iparameters

ipar = iparameters.IParameters(
    theStudy.GetModuleParameters("Interface Applicative", "SMESH", 1)
)

# Set up entries:
# set up entry SMESH_3 (mesh) parameters
ipar.setParameter("SMESH_3", "VTKViewer_0_Visibility", "On")
ipar.setParameter("SMESH_3", "VTKViewer_0_Representation", "2")
ipar.setParameter("SMESH_3", "VTKViewer_0_IsShrunk", "0")
ipar.setParameter("SMESH_3", "VTKViewer_0_Entities", "e:0:f:1:v:0:0d:0:b:0")
ipar.setParameter(
    "SMESH_3",
    "VTKViewer_0_Colors",
    "surface:0:0.666667:1:backsurface:100:volume:1:0:0.666667:-100:edge:0:0.666667:1:node:1:0:0:outline:0:0.27451:0:elem0d:0:1:0:ball:0:0.333333:1:orientation:1:1:1",
)
ipar.setParameter(
    "SMESH_3",
    "VTKViewer_0_Sizes",
    "line:1:outline:1:elem0d:5:ball:10:1:shrink:0.75:orientation:0.1:0",
)
ipar.setParameter("SMESH_3", "VTKViewer_0_PointMarker", "std:1:9")
ipar.setParameter("SMESH_3", "VTKViewer_0_Opacity", "1")
ipar.setParameter("SMESH_3", "VTKViewer_0_ClippingPlane", "Off")
# set up entry SMESH_4 (myCurveLinearMesh) parameters
ipar.setParameter("SMESH_4", "VTKViewer_0_Visibility", "On")
ipar.setParameter("SMESH_4", "VTKViewer_0_Representation", "1")
ipar.setParameter("SMESH_4", "VTKViewer_0_IsShrunk", "0")
ipar.setParameter("SMESH_4", "VTKViewer_0_Entities", "e:1:f:0:v:0:0d:0:b:0")
ipar.setParameter(
    "SMESH_4",
    "VTKViewer_0_Colors",
    "surface:0:0.666667:1:backsurface:100:volume:1:0:0.666667:-100:edge:0:0.666667:1:node:1:0:0:outline:0:0.27451:0:elem0d:0:1:0:ball:0:0.333333:1:orientation:1:1:1",
)
ipar.setParameter(
    "SMESH_4",
    "VTKViewer_0_Sizes",
    "line:1:outline:1:elem0d:5:ball:10:1:shrink:0.75:orientation:0.1:0",
)
ipar.setParameter("SMESH_4", "VTKViewer_0_PointMarker", "std:1:9")
ipar.setParameter("SMESH_4", "VTKViewer_0_Opacity", "1")
ipar.setParameter("SMESH_4", "VTKViewer_0_ClippingPlane", "Off")
# set up entry SMESH_5 (Extruded) parameters
ipar.setParameter("SMESH_5", "VTKViewer_0_Visibility", "On")
ipar.setParameter("SMESH_5", "VTKViewer_0_Representation", "2")
ipar.setParameter("SMESH_5", "VTKViewer_0_IsShrunk", "0")
ipar.setParameter("SMESH_5", "VTKViewer_0_Entities", "e:0:f:0:v:1:0d:0:b:0")
ipar.setParameter(
    "SMESH_5",
    "VTKViewer_0_Colors",
    "surface:0:0.666667:1:backsurface:100:volume:1:0:0.666667:-100:edge:0:0.666667:1:node:1:0:0:outline:0:0.27451:0:elem0d:0:1:0:ball:0:0.333333:1:orientation:1:1:1",
)
ipar.setParameter(
    "SMESH_5",
    "VTKViewer_0_Sizes",
    "line:1:outline:1:elem0d:5:ball:10:1:shrink:0.75:orientation:0.1:0",
)
ipar.setParameter("SMESH_5", "VTKViewer_0_PointMarker", "std:1:9")
ipar.setParameter("SMESH_5", "VTKViewer_0_Opacity", "1")
ipar.setParameter("SMESH_5", "VTKViewer_0_ClippingPlane", "Off")
# set up entry SMESH_6 (Extruded) parameters
ipar.setParameter("SMESH_6", "VTKViewer_0_Visibility", "On")
ipar.setParameter("SMESH_6", "VTKViewer_0_Representation", "2")
ipar.setParameter("SMESH_6", "VTKViewer_0_IsShrunk", "0")
ipar.setParameter("SMESH_6", "VTKViewer_0_Entities", "e:1:f:1:v:1:0d:1:b:1")
ipar.setParameter(
    "SMESH_6",
    "VTKViewer_0_Colors",
    "surface:0:0.666667:1:backsurface:100:volume:1:0:0.666667:-100:edge:0:0.666667:1:node:1:0:0:outline:0:0.27451:0:elem0d:0:1:0:ball:0:0.333333:1:orientation:1:1:1",
)
ipar.setParameter(
    "SMESH_6",
    "VTKViewer_0_Sizes",
    "line:1:outline:1:elem0d:5:ball:10:1:shrink:0.75:orientation:0.1:0",
)
ipar.setParameter("SMESH_6", "VTKViewer_0_PointMarker", "std:1:9")
ipar.setParameter("SMESH_6", "VTKViewer_0_Opacity", "1")
ipar.setParameter("SMESH_6", "VTKViewer_0_ClippingPlane", "Off")


if salome.sg.hasDesktop():
    salome.sg.updateObjBrowser(True)
    iparameters.getSession().restoreVisualState(1)

import libSALOME_Swig

gui = libSALOME_Swig.SALOMEGUI_Swig()
gui.AddIObject(salome.ObjectToID(mesh_1.GetMesh()))
gui.AddIObject(salome.ObjectToID(mesh_3.GetMesh()))
gui.AddIObject(salome.ObjectToID(mesh_4.GetMesh()))
