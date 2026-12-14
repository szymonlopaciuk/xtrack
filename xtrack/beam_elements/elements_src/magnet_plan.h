// copyright ############################### //
// This file is part of the Xtrack Package.  //
// Copyright (c) CERN, 2023.                 //
// ######################################### //
#ifndef XTRACK_MAGNET_PLAN_H
#define XTRACK_MAGNET_PLAN_H

#include "xtrack/headers/common.h"
#include "xtrack/beam_elements/elements_src/magnet_config.h"
#ifdef XTRACK_TPSA_TRACK
#include <new>
#endif

// The arrays the plan refers to are held by address: the multipoles (of the
// element or knl_tot of the plan), the radiation record
#define MAGNET_PLAN_ADDR(ptr) ((int64_t)(uintptr_t)(ptr))

GPUFUN XT_INLINE
const xt_float_or_tpsa* MagnetField_knl(const MagnetField field) {
    return (const xt_float_or_tpsa*)(uintptr_t)MagnetField_get_knl(field);
}

GPUFUN XT_INLINE
const xt_float_or_tpsa* MagnetField_ksl(const MagnetField field) {
    return (const xt_float_or_tpsa*)(uintptr_t)MagnetField_get_ksl(field);
}


// The radiation record of a body (held by address in the plan)
#if !defined(XTRACK_TPSA_TRACK) && !defined(XTRACK_MULTIPOLE_NO_SYNRAD)
GPUFUN XT_INLINE
SynchrotronRadiationRecordData MagnetBody_radiation_record(const MagnetBody body) {
    return (SynchrotronRadiationRecordData)(uintptr_t)MagnetBody_get_radiation_record(body);
}
#endif


// Reset the settings of a face: all fringes switched off and no patch
GPUFUN
void MagnetFace_reset(MagnetFace face, const uint8_t is_exit_face) {
    MagnetFace_set_flags(face, 0);
    MagnetFace_set_is_exit_face(face, is_exit_face);
    MagnetFace_set_angle(face, 0);
    MagnetFace_set_angle_fdown(face, 0);
    MagnetFace_set_fint(face, 0);
    MagnetFace_set_hgap(face, 0);
    MagnetFace_set_f1(face, 0);
    MagnetFace_set_f2(face, 0);
    MagnetFace_set_has_ks(face, 0);
    MagnetFace_set_ks(face, 0);
    MagnetFace_set_has_patch(face, 0);
    MagnetFace_set_patch_angle(face, 0);
    MagnetFace_set_patch_dx(face, 0);
}


// A face of the element (is_exit_face) in the plan: the entry face is crossed
// first when tracking forward, last when backtracking
GPUFUN XT_INLINE
MagnetFace MagnetPlan_face(MagnetPlan plan, const uint8_t is_exit_face, const uint8_t backtrack) {
    return (is_exit_face == backtrack) ? MagnetPlan_getp_first_face(plan)
                                       : MagnetPlan_getp_second_face(plan);
}

// A face of the element, reset, for the element to set before MagnetPlan_prepare
GPUFUN XT_INLINE
MagnetFace MagnetPlan_new_face(
    MagnetPlan plan, const uint8_t is_exit_face, const uint8_t backtrack
) {
    const MagnetFace face = MagnetPlan_face(plan, is_exit_face, backtrack);
    MagnetFace_reset(face, is_exit_face);
    return face;
}


#ifdef XTRACK_TPSA_TRACK
// Call f on the address of every strength of a plan
template <class F>
void MagnetPlan_for_each_strength(MagnetPlan plan, F f) {
    const MagnetField field = MagnetPlan_getp_field(plan);
    const MagnetBody body = MagnetPlan_getp_body(plan);
    const MagnetDrift drift = MagnetBody_getp_drift(body);
    const MagnetKick kick = MagnetBody_getp_kick(body);
    for (int ii = 0; ii <= MAGNET_K_ORDER; ii++) {
        f(MagnetField_getp1_knorm(field, ii));
        f(MagnetField_getp1_kskew(field, ii));
        f(MagnetKick_getp1_knl_main(kick, ii));
        f(MagnetKick_getp1_ksl_main(kick, ii));
    }
    for (int ii = 0; ii < 2; ii++) {
        f(MagnetField_getp1_r21(field, ii));
        f(MagnetField_getp1_r43(field, ii));
    }
    f(MagnetField_getp_ks(field));
    f(MagnetField_getp_k0(field));
    f(MagnetField_getp_k1(field));
    f(MagnetField_getp_k1s(field));
    f(MagnetDrift_getp_k0(drift));
    f(MagnetDrift_getp_k1(drift));
    f(MagnetDrift_getp_ks(drift));
    f(MagnetKick_getp_k0_h_coeff(kick));
    f(MagnetKick_getp_k1_h_coeff(kick));
    for (int ii = 0; ii < MagnetPlan_len_knl_tot(plan); ii++) {
        f(MagnetPlan_getp1_knl_tot(plan, ii));
        f(MagnetPlan_getp1_ksl_tot(plan, ii));
    }
}

// Each magnetic element, when tracking, gets a plan. When TPSA tracking is
// enabled the TPSA fields of the plan must be initialised at the beginning
// and destroyed at the end of tracking of said element. TPSAs are created
// on the xt_tpsa::default_scope only for the lifetime of the plan.
struct MagnetPlanTpsaStorage {
    // Reserve zeroed memory for the Xobjects plan, aligned for its 8-byte fields.
    // This reserves space for the TPSA objects but does not construct them.
    alignas(8) char data[MAGNET_PLAN_SIZE] = {};

    MagnetPlanTpsaStorage() {
        // The generated accessors expose strength slots as double*, but during TPSA
        // tracking each slot holds an xt_float_or_tpsa object instead of a double.
        // "Placement new" constructs that object at the existing address p; it does
        // not allocate another slot. The zero-valued TPSA uses the active default
        // prototype, just as xt_float_or_tpsa value = 0. would elsewhere in tracking.
        MagnetPlan_for_each_strength(plan(), [](double* p) {
            new (p) xt_float_or_tpsa(0.);
        });
    }

    ~MagnetPlanTpsaStorage() {
        // Call each TPSA's destructor to release its coefficient storage. The slots
        // themselves belong to data above, so we must not call delete on them.
        MagnetPlan_for_each_strength(plan(), [](double* p) {
            XT_FLOAT_OR_TPSA_REF(p).~xt_float_or_tpsa();
        });
    }

    // Copying the raw bytes would make two plans own the same TPSA coefficient
    // storage, which would then be freed twice. Disable copying and assignment.
    MagnetPlanTpsaStorage(const MagnetPlanTpsaStorage&) = delete;
    MagnetPlanTpsaStorage& operator=(const MagnetPlanTpsaStorage&) = delete;

    // Expose the memory through the generated Xobjects plan API, without copying it.
    MagnetPlan plan() {
        return (MagnetPlan)(void*)data;
    }
};
#endif

#endif // XTRACK_MAGNET_PLAN_H
