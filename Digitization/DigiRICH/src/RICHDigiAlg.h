#ifndef RICH_DIGI_ALG_H
#define RICH_DIGI_ALG_H

#include "k4FWCore/DataHandle.h"
#include "GaudiKernel/Algorithm.h"
#include "GaudiKernel/IRndmGenSvc.h"
#include "GaudiKernel/RndmGenerators.h"

#include "edm4hep/EDM4hepVersion.h"
#include "edm4hep/SimTrackerHitCollection.h"
#if edm4hep_VERSION >= EDM4HEP_VERSION(1, 0, 0)
#include "edm4hep/TrackerHit3DCollection.h"
#include "edm4hep/TrackerHitSimTrackerHitLinkCollection.h"
#else
#include "edm4hep/TrackerHitCollection.h"
#include "edm4hep/MCRecoTrackerAssociationCollection.h"
#endif

#include <DDRec/DetectorData.h>
#include <DDRec/CellIDPositionConverter.h>
#include "DetInterface/IGeomSvc.h"

#include <vector>

class TGeoNode;

class RICHDigiAlg : public Algorithm {
public:
#if edm4hep_VERSION >= EDM4HEP_VERSION(1, 0, 0)
    using DigiHitCollection = edm4hep::TrackerHit3DCollection;
    using DigiHitAssociationCollection = edm4hep::TrackerHitSimTrackerHitLinkCollection;
#else
    using DigiHitCollection = edm4hep::TrackerHitCollection;
    using DigiHitAssociationCollection = edm4hep::MCRecoTrackerAssociationCollection;
#endif

    RICHDigiAlg(const std::string& name, ISvcLocator* svcLoc);

    virtual StatusCode initialize() override;
    virtual StatusCode execute() override;
    virtual StatusCode finalize() override;

protected:
    SmartIF<IGeomSvc> m_geosvc;
    SmartIF<IRndmGenSvc> m_randSvc;
    dd4hep::rec::CellIDPositionConverter* m_cellIDConverter;
    int _nEvt;

    // SiPM modules used to generate dark counts; filled once from the geometry.
    struct NoiseSensor {
        TGeoNode* module = nullptr;
        TGeoNode* envelope = nullptr;
    };
    std::vector<NoiseSensor> m_noiseSensors;
    double m_noiseHalfX = 0.0; // half size of a SiPM module [cm]
    double m_noiseHalfY = 0.0;
    double m_noiseSipmZ = 0.0; // SiPM centre in the module frame [cm]

    // --- physics parameters ---
    Gaudi::Property<float> m_darkRate{this, "DarkRate", 50.0, "Dark count rate in kHz per channel"};
    Gaudi::Property<float> m_crossTalkProb{this, "CrossTalkProb", 0.05, "Probability of optical crosstalk"};
    Gaudi::Property<float> m_readoutWindow{this, "ReadoutWindow", 10.0, "Readout window in ns, relative to the first optical hit of the event"};
    Gaudi::Property<int>   m_nTotalChannels{this, "NTotalChannels", 808000, "Total number of SiPM channels"};
    Gaudi::Property<double> m_opticalHitEnergyMax{this, "OpticalHitEnergyMax", 1.0e-6,
                                                  "Largest energy deposit [GeV] still treated as an optical photon (1 keV). "
                                                  "This is an energy-only veto: a Cherenkov photon carries a few eV, while "
                                                  "tracker deposits are at least keV, so the cut separates them reliably. A "
                                                  "fully rigorous optical-hit flag would need the simulation sensitive "
                                                  "detector to mark optical photons (tracker SDs do not store the PDG)."};
    Gaudi::Property<double> m_noiseRMin{this, "NoiseRMin", 241.0, "Inner radius of the SiPM plane used for dark counts [mm]"};
    Gaudi::Property<double> m_noiseRMax{this, "NoiseRMax", 562.0, "Outer radius of the SiPM plane used for dark counts [mm]"};
    Gaudi::Property<double> m_noiseZ{this, "NoiseZ", 0.0,
                                     "Distance of the SiPM plane from the interaction point [mm]; 0 = locate the "
                                     "centre of the SiPM sensitive thickness from the loaded geometry (recommended, "
                                     "works for both detector locations)"};

    // --- input/output collection handles ---
    // The first argument is the default collection name; the input defaults
    // to "CherenkovCollection" in C++.
    DataHandle<edm4hep::SimTrackerHitCollection> r_SimHitCol{"CherenkovCollection", Gaudi::DataHandle::Reader, this};
    DataHandle<DigiHitCollection>    w_DigiHitCol{"DigiCherenkovHits", Gaudi::DataHandle::Writer, this};
    DataHandle<DigiHitAssociationCollection> w_AssoCol{"DigiCherenkovHitsAssociation", Gaudi::DataHandle::Writer, this};
};

#endif
