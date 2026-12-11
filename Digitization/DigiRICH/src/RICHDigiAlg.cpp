#include "RICHDigiAlg.h"

#include "edm4hep/SimTrackerHit.h"
#include "edm4hep/TrackerHit.h"
#include "edm4hep/Vector3d.h"

#include "DD4hep/Detector.h"
#include <DD4hep/Objects.h>

#include <TGeoBBox.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <TGeoVolume.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <utility>
#include <vector>

DECLARE_COMPONENT(RICHDigiAlg)

namespace {

double flat(IRndmGenSvc* svc) {
    return svc->generator(Rndm::Flat(0.0, 1.0))->shoot();
}

int poisson(IRndmGenSvc* svc, double mean) {
    if (mean <= 0.0) return 0;
    return static_cast<int>(svc->generator(Rndm::Poisson(mean))->shoot());
}

// Local z translation of a placed volume with respect to its mother.
double local_z(TGeoNode* node) {
    if (!node || !node->GetMatrix()) return 0.0;
    return node->GetMatrix()->GetTranslation()[2];
}

// First daughter of `mother` whose node or volume name contains `needle`.
TGeoNode* find_child(TGeoNode* mother, const char* needle) {
    if (!mother || !mother->GetVolume()) return nullptr;
    TGeoVolume* vol = mother->GetVolume();
    const std::string pattern(needle);
    for (int i = 0; i < vol->GetNdaughters(); ++i) {
        TGeoNode* d = vol->GetNode(i);
        if (!d) continue;
        const char* name = d->GetName();
        const char* vname = d->GetVolume() ? d->GetVolume()->GetName() : nullptr;
        if ((name && std::string(name).find(pattern) != std::string::npos) ||
            (vname && std::string(vname).find(pattern) != std::string::npos)) {
            return d;
        }
    }
    return nullptr;
}

} // namespace

RICHDigiAlg::RICHDigiAlg(const std::string& name, ISvcLocator* svcLoc)
  : Algorithm(name, svcLoc), _nEvt(0), m_cellIDConverter(nullptr) {

    declareProperty("SimTrackHitCollection", r_SimHitCol, "Handle of the Input SimTrackerHit collection");
    declareProperty("DigiTrackerHitCollection", w_DigiHitCol, "Handle of Digi TrackerHit collection");
    declareProperty("DigiTrackerHitAssociation", w_AssoCol, "Handle of Association collection");
}

StatusCode RICHDigiAlg::initialize() {
    m_geosvc = service<IGeomSvc>("GeomSvc");
    if (!m_geosvc) throw std::runtime_error("RICHDigiAlg : Failed to find GeomSvc ...");

    dd4hep::Detector* m_dd4hep = m_geosvc->lcdd();
    if (!m_dd4hep) throw std::runtime_error("RICHDigiAlg : Failed to get dd4hep::Detector ...");

    m_cellIDConverter = new dd4hep::rec::CellIDPositionConverter(*m_dd4hep);

    // Dark counts are generated inside the SiPM modules of the RICH. The module
    // list and the sensor plane are therefore looked up once in the loaded
    // geometry: sampling inside the modules always maps to the RICH readout and
    // keeps the two z sides symmetric. Sampling arbitrary points of the detector
    // instead would let the position converter walk the whole geometry, and a
    // point can fall inside a sensitive volume without segmentation (an ITK
    // sensor, for instance), which aborts the job.
    if (m_darkRate.value() <= 0.0) {
        info() << "DarkRate = 0: dark counts are disabled, the SiPM plane is not needed." << endmsg;
    } else {
        bool found = false;
        dd4hep::DetElement rich = m_dd4hep->detector("Cherenkov");
        if (rich.isValid()) {
            TGeoNode* assembly = rich.placement().ptr();
            TGeoNode* envelope = nullptr;
            TGeoVolume* assembly_vol = assembly ? assembly->GetVolume() : nullptr;
            if (assembly_vol) {
                for (int i = 0; i < assembly_vol->GetNdaughters(); ++i) {
                    TGeoNode* d = assembly_vol->GetNode(i);
                    if (d && local_z(d) > 0.0) { envelope = d; break; } // +z copy
                }
            }
            TGeoNode* module = envelope ? find_child(envelope, "PD_Module") : nullptr;
            TGeoNode* sipm = module ? find_child(module, "SiPM_Sensor") : nullptr;
            if (envelope && module && sipm && assembly_vol) {
                m_noiseSipmZ = local_z(sipm);
                const double plane_z_mm = 10.0 * (local_z(assembly) + local_z(envelope) +
                                                  local_z(module) + m_noiseSipmZ);
                // Modules of both detector sides; the local transforms take care
                // of the rotation of the -z copy.
                for (int e = 0; e < assembly_vol->GetNdaughters(); ++e) {
                    TGeoNode* env = assembly_vol->GetNode(e);
                    if (!env || !env->GetVolume()) continue;
                    TGeoVolume* env_vol = env->GetVolume();
                    for (int i = 0; i < env_vol->GetNdaughters(); ++i) {
                        TGeoNode* m = env_vol->GetNode(i);
                        const char* name = m ? m->GetName() : nullptr;
                        if (name && std::string(name).find("PD_Module") != std::string::npos) {
                            // Keep the configurable annular range of the plane.
                            const double* t = m->GetMatrix() ? m->GetMatrix()->GetTranslation() : nullptr;
                            const double r_mm = t ? 10.0 * std::hypot(t[0], t[1]) : 0.0;
                            if (t && r_mm >= m_noiseRMin.value() && r_mm <= m_noiseRMax.value()) {
                                m_noiseSensors.push_back({m, env});
                            }
                        }
                    }
                }
                const auto* sipm_box = dynamic_cast<const TGeoBBox*>(sipm->GetVolume()->GetShape());
                if (sipm_box) {
                    m_noiseHalfX = sipm_box->GetDX();
                    m_noiseHalfY = sipm_box->GetDY();
                }
                found = !m_noiseSensors.empty() && m_noiseHalfX > 0.0 && m_noiseHalfY > 0.0;
                if (found) {
                    info() << "SiPM plane located from the RICH geometry at z = " << plane_z_mm
                           << " mm (centre of the sensitive thickness); " << m_noiseSensors.size()
                           << " modules available for dark counts." << endmsg;
                }
            }
        }
        if (!found) {
            error() << "Could not locate the SiPM modules in the Cherenkov DetElement." << endmsg;
            return StatusCode::FAILURE;
        }
    }

    m_randSvc = service<IRndmGenSvc>("RndmGenSvc");
    if (!m_randSvc) throw std::runtime_error("RICHDigiAlg : Failed to find RndmGenSvc ...");

    info() << "RICHDigiAlg initialized successfully." << endmsg;
    return Algorithm::initialize();
}

StatusCode RICHDigiAlg::execute() {
    const edm4hep::SimTrackerHitCollection* simHitCol = r_SimHitCol.get();
    auto digiHitCol = w_DigiHitCol.createAndPut();
    auto assoCol = w_AssoCol.createAndPut();

    if (!simHitCol) {
        warning() << "Not found SimTrackerHitCollection!" << endmsg;
        return StatusCode::SUCCESS;
    }

    struct ChannelData {
        std::vector<std::pair<double, edm4hep::SimTrackerHit>> hits;
        int n_noise = 0;
        double t_noise_first = std::numeric_limits<double>::max();
    };
    std::map<unsigned long long, ChannelData> channel_map;

    const double energy_max = m_opticalHitEnergyMax.value();
    int n_non_optical = 0;
    double t_first = std::numeric_limits<double>::max();

    // -----------------------------------------------------------------------
    // 1. Optical SimHits, grouped by channel.
    // The RICH uses the generic tracker sensitive detector, which also records
    // non-optical energy deposits (e.g. a charged particle crossing the SiPM).
    // A photoelectron corresponds to a few-eV optical photon, so the deposits
    // above OpticalHitEnergyMax (1 keV by default) are not counted as PE.
    // This is an energy-only separation, which is accurate for Cherenkov light
    // in this detector: the photon energy is O(eV), while a track crossing the
    // thin SiPM layer deposits at least keV. The rigorous alternative is to make
    // the simulation SD flag optical photons (tracker SimHits do not store the
    // PDG), which would require a custom SD and is kept as a future option.
    // -----------------------------------------------------------------------
    for (int i = 0; i < simHitCol->size(); ++i) {
        auto simHit = simHitCol->at(i);
        if (simHit.getEDep() > energy_max) {
            ++n_non_optical;
            continue;
        }
        double time = simHit.getTime();
        channel_map[simHit.getCellID()].hits.emplace_back(time, simHit);
        t_first = std::min(t_first, time);
    }
    if (channel_map.empty()) t_first = 0.0;

    const double window = m_readoutWindow.value();

    // -----------------------------------------------------------------------
    // 1b. Dark-count noise.
    // One dark count is one PE of a randomly chosen SiPM module, at a random
    // position inside it, i.e. a real channel of the loaded geometry. The module
    // list covers both detector sides, so the two z halves get the same rate,
    // and the sampled points always stay inside the RICH.
    // -----------------------------------------------------------------------
    int n_noise_total = 0;
    int n_noise_failed = 0;
    if (!m_noiseSensors.empty()) {
        const double mean_noise =
            m_darkRate.value() * 1.0e3 * window * 1.0e-9 * m_nTotalChannels.value();
        n_noise_total = poisson(m_randSvc.get(), mean_noise);
        for (int i = 0; i < n_noise_total; ++i) {
            const auto& sensor =
                m_noiseSensors[static_cast<size_t>(flat(m_randSvc.get()) * m_noiseSensors.size())];
            // Default: centre of the SiPM thickness. An explicit NoiseZ [mm] is
            // converted to the module frame, so an asymmetric plane can be
            // studied without assuming a particular rotation of the -z copy.
            double z_module = m_noiseSipmZ;
            if (m_noiseZ.value() > 0.0) {
                double centre[3] = {0.0, 0.0, 0.0};
                double env_centre[3];
                double world_centre[3];
                sensor.module->LocalToMaster(centre, env_centre);
                sensor.envelope->LocalToMaster(env_centre, world_centre);
                const double side = (local_z(sensor.envelope) > 0.0) ? 1.0 : -1.0;
                const double world[3] = {world_centre[0], world_centre[1],
                                         side * m_noiseZ.value() / 10.0};
                double env_frame[3];
                double module_frame[3];
                sensor.envelope->MasterToLocal(world, env_frame);
                sensor.module->MasterToLocal(env_frame, module_frame);
                z_module = module_frame[2];
            }
            const double local[3] = {(2.0 * flat(m_randSvc.get()) - 1.0) * m_noiseHalfX,
                                     (2.0 * flat(m_randSvc.get()) - 1.0) * m_noiseHalfY,
                                     z_module};
            double env_point[3];
            double world_point[3];
            sensor.module->LocalToMaster(local, env_point);
            sensor.envelope->LocalToMaster(env_point, world_point);
            const auto cell_id = m_cellIDConverter->cellID(
                dd4hep::Position(world_point[0], world_point[1], world_point[2]));
            if (!cell_id) {
                ++n_noise_failed;
                continue;
            }
            ChannelData& channel = channel_map[cell_id];
            ++channel.n_noise;
            channel.t_noise_first = std::min(channel.t_noise_first,
                                             t_first + flat(m_randSvc.get()) * window);
        }
        if (n_noise_failed > 0) {
            warning() << n_noise_failed << " of " << n_noise_total
                      << " dark-count samples did not map to a RICH channel." << endmsg;
        }
    }

    // -----------------------------------------------------------------------
    // 2. Readout window and per-channel merge.
    // The window is relative to the first optical hit of the event: it is the
    // integration window of the readout, not the absolute arrival time.
    // -----------------------------------------------------------------------
    for (auto& entry : channel_map) {
        unsigned long long cellID = entry.first;
        auto& hits = entry.second.hits;
        std::sort(hits.begin(), hits.end(),
                  [](const std::pair<double, edm4hep::SimTrackerHit>& a,
                     const std::pair<double, edm4hep::SimTrackerHit>& b) { return a.first < b.first; });

        std::vector<edm4hep::SimTrackerHit> accepted;
        double t_signal = std::numeric_limits<double>::max();
        for (auto& h : hits) {
            double relative_time = h.first - t_first;
            if (relative_time < 0.0 || relative_time >= window) continue;
            if (accepted.empty()) t_signal = h.first;
            accepted.push_back(h.second);
        }

        // Optical crosstalk: extra PEs without a SimHit, therefore not part of
        // the truth association.
        int n_pe = static_cast<int>(accepted.size());
        for (int k = 0; k < static_cast<int>(accepted.size()); ++k) {
            if (flat(m_randSvc.get()) < m_crossTalkProb.value()) ++n_pe;
        }
        n_pe += entry.second.n_noise;
        if (n_pe == 0) continue;

        // Signal, crosstalk and dark counts of one channel are merged into a
        // single output hit, timed with the first PE.
        const double earliest = std::min(t_signal, entry.second.t_noise_first);

        auto digiHit = digiHitCol->create();
        digiHit.setCellID(cellID);
        digiHit.setTime(earliest);
        digiHit.setEDep(n_pe);

        dd4hep::Position position = m_cellIDConverter->position(cellID);
        edm4hep::Vector3d vpos(position.x() * 10, position.y() * 10, position.z() * 10);
        digiHit.setPosition(vpos);

        // Only the SimHits that contributed to this readout window are linked.
        for (auto& sim_hit : accepted) {
            auto asso = assoCol->create();
#if edm4hep_VERSION >= EDM4HEP_VERSION(1, 0, 0)
            asso.setFrom(digiHit);
            asso.setTo(sim_hit);
#else
            asso.setRec(digiHit);
            asso.setSim(sim_hit);
#endif
            asso.setWeight(1.0 / accepted.size());
        }
    }

    // Per-event summary, for monitoring.
    info() << "Event " << _nEvt << " | Optical SimHits: " << (simHitCol->size() - n_non_optical)
           << " (rejected non-optical: " << n_non_optical << ")"
           << " | Fired channels: " << digiHitCol->size()
           << " | Dark counts: " << n_noise_total << endmsg;

    _nEvt++;
    return StatusCode::SUCCESS;
}

StatusCode RICHDigiAlg::finalize() {
    info() << "Processed " << _nEvt << " events in RICHDigiAlg" << endmsg;
    if (m_cellIDConverter) {
        delete m_cellIDConverter;
        m_cellIDConverter = nullptr;
    }
    return Algorithm::finalize();
}
