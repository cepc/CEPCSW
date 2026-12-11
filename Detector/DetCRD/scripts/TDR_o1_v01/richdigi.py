#!/usr/bin/env python
import os
from Gaudi.Configuration import *

from Configurables import k4DataSvc
dsvc = k4DataSvc("EventDataSvc", input="CherenkovSim_pi.root")

from Configurables import RndmGenSvc, HepRndm__Engine_CLHEP__RanluxEngine_
seed = [12340]
# rndmengine = HepRndm__Engine_CLHEP__RanluxEngine_() # The default engine in Gaudi                                                                                                                                            
rndmengine = HepRndm__Engine_CLHEP__HepJamesRandom_("RndmGenSvc.Engine") # The default engine in Geant4                                                                                                                        
rndmengine.SetSingleton = True
rndmengine.Seeds = seed

rndmgensvc = RndmGenSvc("RndmGenSvc")
rndmgensvc.Engine = rndmengine.name()

geometry_option = "TDR_o1_v01/TDR_o1_v01-onlyRICH.xml"

if not os.getenv("DETCRDROOT"):
    print("Can't find the geometry. Please setup envvar DETCRDROOT." )
    sys.exit(-1)

geometry_path = os.path.join(os.getenv("DETCRDROOT"), "compact", geometry_option)
if not os.path.exists(geometry_path):
    print("Can't find the compact geometry file: %s"%geometry_path)
    sys.exit(-1)

from Configurables import DetGeomSvc
geosvc = DetGeomSvc("GeomSvc")
geosvc.compact = geometry_path

from Configurables import MarlinEvtSeeder
evtseeder = MarlinEvtSeeder("EventSeeder")

from Configurables import GearSvc
gearsvc = GearSvc("GearSvc")

from Configurables import TrackSystemSvc
tracksystemsvc = TrackSystemSvc("TrackSystemSvc")

from Configurables import SimplePIDSvc
pidsvc = SimplePIDSvc("SimplePIDSvc")
cepcswdatatop = "/cvmfs/cepcsw.ihep.ac.cn/prototype/releases/data/latest"
pidsvc.ParFile = os.path.join(cepcswdatatop, "CEPCSWData/offline-data/Service/SimplePIDSvc/data/dNdx_TPC.root")

from Configurables import PodioInput
podioinput = PodioInput("PodioReader", collections=[
    "MCParticle",
    "CherenkovCollection"
])

from Configurables import RICHDigiAlg
rich_digi = RICHDigiAlg("RICHDigiAlg")

rich_digi.SimTrackHitCollection = "CherenkovCollection"

rich_digi.DigiTrackerHitCollection = "DigiCherenkovHits"
rich_digi.DigiTrackerHitAssociation = "DigiCherenkovHitsAssociation"

# Physics parameters.
rich_digi.DarkRate = 100.0 # kHz / channel
rich_digi.CrossTalkProb = 0.05 # nominal; the digitized output is binary
# Integration window of the readout, relative to the first optical hit of the
# event. 10 ns covers the arrival-time spread of the Cherenkov photons.
rich_digi.ReadoutWindow = 10.0
# Plane of the SiPM sensors used to place the dark counts. The radius range is
# the sensitive annulus; the z plane is detected from the loaded geometry by
# default, so the same script works for both detector locations. Set NoiseZ
# explicitly [mm] to override the detection.
rich_digi.NoiseRMin = 241.0 # mm
rich_digi.NoiseRMax = 552.0 # mm
rich_digi.NoiseZ = 0.0 # 0 = detect the plane from the geometry

from Configurables import PodioOutput
out = PodioOutput("outputalg")
out.filename = "Cherenkov_pi_Digitized.root"
out.outputCommands = ["keep *"]

from Configurables import ApplicationMgr
mgr = ApplicationMgr(
    TopAlg = [podioinput, rich_digi, out],
    EvtSel = 'NONE',
    EvtMax = -1,
    ExtSvc = [dsvc, rndmengine, rndmgensvc, geosvc],
    HistogramPersistency = 'ROOT',
    OutputLevel = INFO
)