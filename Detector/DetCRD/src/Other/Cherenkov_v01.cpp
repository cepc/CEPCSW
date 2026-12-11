// Generic driver for the aerogel RICH: builds the envelope, the radiator,
// wall and mirror layers, and the photodetector modules from the compact XML.
// Both the layer list and the photodetector component list are data driven,
// so new module components only need to be described in the XML.

#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/OpticalSurfaces.h"
#include <cmath>
#include <algorithm>

using namespace std;
using namespace dd4hep;
using namespace dd4hep::detail;

static Ref_t create_detector(Detector& theDetector, xml_h e, SensitiveDetector sens) {
    xml_det_t x_det = e;
    string det_name = x_det.nameStr();
    int det_id = x_det.id();

    DetElement cherenkov(det_name, det_id);
    Volume motherVol = theDetector.pickMotherVolume(cherenkov);

    // Envelope dimensions from the XML.
    xml_dim_t dim = x_det.dimensions();
    double env_rmin = dim.rmin();
    double env_rmax = dim.rmax();
    double env_dz = dim.dz();

    // Global start position from the XML constants.
    double global_z_start = theDetector.constant<double>("Cherenkov_Global_Z_Start");

    // Envelope centre in world coordinates.
    double env_global_center_Z = global_z_start + env_dz;

    // Envelope volume.
    Tube env_shape(env_rmin, env_rmax, env_dz);
    Volume env_vol(det_name + "_envelope", env_shape, theDetector.material("OpticalAir"));

    if (x_det.hasAttr(_U(vis))) {
        env_vol.setVisAttributes(theDetector, x_det.visStr());
    } else {
        env_vol.setVisAttributes(theDetector.visAttributes("SeeThrough"));
    }

    // Side A (+Z) and side B (-Z) are put in one material-less assembly, which
    // is then placed once in the mother volume. The volume manager only scans
    // the subtrees of placed direct children of the world, so this keeps both
    // copies below the single placed Cherenkov DetElement; a separate sibling
    // placement would leave its G4 paths and cellIDs unregistered.
    Assembly env_assembly(det_name + "_assembly");
    PlacedVolume env_phv_A = env_assembly.placeVolume(env_vol, Position(0, 0, env_global_center_Z));
    env_phv_A.addPhysVolID("system", det_id).addPhysVolID("side", 1);

    Transform3D tr_B(RotationY(M_PI), Position(0, 0, -env_global_center_Z));
    PlacedVolume env_phv_B = env_assembly.placeVolume(env_vol, tr_B);
    env_phv_B.addPhysVolID("system", det_id).addPhysVolID("side", -1);

    PlacedVolume assembly_phv = motherVol.placeVolume(env_assembly);
    assembly_phv.addPhysVolID("system", det_id);
    cherenkov.setPlacement(assembly_phv);

    // Optical surfaces used by the RICH.
    OpticalSurfaceManager surfMgr = theDetector.surfaceManager();
    OpticalSurface sipm_surf = surfMgr.opticalSurface("SiPM_surf");
    OpticalSurface esr_surf = surfMgr.opticalSurface("ESR_surf");

    // 1. Radiator, wall and mirror layers.
    for (xml_coll_t c(x_det, _U(layer)); c; ++c) {
        xml_comp_t x_layer = c;
        int layer_id = x_layer.id();
        double rmin = x_layer.rmin();
        double rmax = x_layer.rmax();
        double thickness = x_layer.thickness();
        double z_rel = x_layer.z_offset();

        // Local z inside the envelope (envelope centre = 0).
        double z_local = z_rel - env_dz;

        Material mat = theDetector.material(x_layer.materialStr());
        Tube layer_shape(rmin, rmax, thickness / 2.0);
        Volume layer_vol(det_name + "_layer_" + to_string(layer_id), layer_shape, mat);
        layer_vol.setVisAttributes(theDetector, x_layer.visStr());

        if (x_layer.isSensitive()) layer_vol.setSensitiveDetector(sens);

        Position pos(0, 0, z_local);
        PlacedVolume layer_pv = env_vol.placeVolume(layer_vol, pos);

        // Only sensitive layers carry a "layer" volume ID. The readout does
        // not define that field (unless the photon-level check layout adds
        // it), and encoding it for passive layers breaks the digitization.
        if (x_layer.isSensitive()) layer_pv.addPhysVolID("layer", layer_id);

        // Attach the reflector surface to the ESR layer.
        if (x_layer.materialStr() == "G4_ESR" && esr_surf.isValid()) {
            SkinSurface esr_skin(theDetector, cherenkov, "ESR_SkinSurface_" + to_string(layer_id), esr_surf, layer_vol);
        }
    }

    // 2. Photodetector modules.
    xml_comp_t x_pd = x_det.child(_Unicode(photondetector));
    if (x_pd) {
        xml_dim_t pd_dim = x_pd.dimensions();
        double mod_dx = pd_dim.dx();
        double mod_dy = pd_dim.dy();
        double mod_thickness = pd_dim.thickness();

        xml_comp_t pd_layout = x_pd.child(_Unicode(layout));
        double range_rmin = pd_layout.rmin();
        double range_rmax = pd_layout.rmax();
        double pd_z_rel = pd_layout.attr<double>(_Unicode(z_pos));
        double pd_z_local = pd_z_rel - env_dz;

        // Module envelope holding the stacked components.
        Box mod_shape(mod_dx / 2.0, mod_dy / 2.0, mod_thickness / 2.0);
        Volume mod_vol("PD_Module_Vol", mod_shape, theDetector.material("OpticalAir"));
        if (x_pd.hasAttr(_U(vis))) mod_vol.setVisAttributes(theDetector, x_pd.visStr());

        // Stack the components along local z; the XML order is the order along +z.
        double current_z_in_mod = -mod_thickness / 2.0;
        for (xml_coll_t comp(x_pd, _U(component)); comp; ++comp) {
            xml_comp_t x_comp = comp;
            double comp_thick = x_comp.thickness();
            Material comp_mat = theDetector.material(x_comp.materialStr());
            Box comp_shape(mod_dx/2, mod_dy/2, comp_thick/2);
            Volume comp_vol(x_comp.nameStr(), comp_shape, comp_mat);

            if (x_comp.hasAttr(_U(vis))) comp_vol.setVisAttributes(theDetector, x_comp.visStr());
            if (x_comp.isSensitive()) comp_vol.setSensitiveDetector(sens);

            // Local z of the component inside the module.
            Position comp_pos(0, 0, current_z_in_mod + comp_thick / 2.0);
            mod_vol.placeVolume(comp_vol, comp_pos);

            if (x_comp.nameStr() == "SiPM_Sensor" && sipm_surf.isValid()) {
                SkinSurface sipm_skin(theDetector, cherenkov, "SiPM_SkinSurface", sipm_surf, comp_vol);
            }
            current_z_in_mod += comp_thick;
        }

        // Ring layout of the modules.
        double gap = 0.5 * mm;
        double radial_step = std::max(mod_dx, mod_dy) + gap;
        double current_r = range_rmin + radial_step / 2.0;
        int module_id_counter = 0;

        while (current_r < range_rmax) {
            double circumference = 2 * M_PI * current_r;
            int n_modules = std::floor(circumference / (mod_dx + gap));
            if (n_modules > 0) {
                double d_phi = 2 * M_PI / n_modules;
                for (int i = 0; i < n_modules; ++i) {
                    double phi = i * d_phi;
                    double x = current_r * cos(phi);
                    double y = current_r * sin(phi);

                    Position pos(x, y, pd_z_local);
                    RotationZ rot(phi);
                    Transform3D tr(rot, pos);

                    PlacedVolume pv = env_vol.placeVolume(mod_vol, tr);
                    pv.addPhysVolID("module", module_id_counter);
                    module_id_counter++;
                }
            }
            current_r += radial_step;
        }
        cout << " [INFO] Cherenkov PD Array Constructed: " << module_id_counter << " modules." << endl;
    }

    sens.setType("tracker");
    return cherenkov;
}

DECLARE_DETELEMENT(Cherenkov_v01, create_detector)
