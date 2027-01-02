#include <define.h>

#ifdef GridRiverLakeFlow
MODULE MOD_Grid_RiverLakeLevee
!-------------------------------------------------------------------------------------
! DESCRIPTION:
!
!   Levee (flood protection) module for grid-based river-lake routing.
!   Geometry is ported from CaMa-Flood v4 (Zhao et al., 2025, WRR) and unified
!   directly onto CoLM's Scheme C hypsometric curve:
!      S(h) = A_r * H + integral_0^h max(A_r, A_f(z)) dz
!   so below-base (Case 1) and fully submerged (Case 4) states match CTL
!   identically with zero curve duplication.
!
!   Storage evolution uses an independent dual-pool formulation:
!      - visible pool  V = volwater_ucat (river channel + unprotected side)
!      - protected pool P = levsto       (behind levee crest)
!   coupled with one-way gravity flap-gate / culvert drainage (P -> V only
!   when river stage drops below protected stage, z_v < z_p, with e-folding
!   timescale DEF_LEVEE_DRAIN_TAU). Compared with CaMa-Flood's instantaneous
!   single-pool equilibrium (levee_fldstg), this:
!      1. eliminates unphysical uphill siphoning of overland bifurcation
!         inflow into a higher-stage river below the crest (L x B interaction);
!      2. avoids uphill forced pumping of protected floodwater during recession;
!      3. prevents permanent multi-year protected-side ponding ("bathtub")
!         when two-way FloodFeedback is disabled.
!   Setting DEF_LEVEE_DRAIN_TAU <= 0 recovers a pure closed dual-pool.
!
! Created by CoLM team, March 2026
!-------------------------------------------------------------------------------------

   USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
   USE MOD_Precision
   USE MOD_SPMD_Task
   IMPLICIT NONE
   PRIVATE

   ! ----- Levee parameters (derived in levee_init) -----
   logical,  allocatable :: has_levee     (:)   ! true where levee exists
   real(r8), allocatable :: levee_frc     (:)   ! unprotected fraction [0-1]
   real(r8), allocatable :: levee_hgt     (:)   ! levee crest height above floodplain datum [m]
   real(r8), allocatable :: levee_dst     (:)   ! distance from river center to levee [m]
   real(r8), allocatable :: levee_bashgt  (:)   ! ground elevation at levee position [m]
   real(r8), allocatable :: levee_bassto  (:)   ! storage at levee base [m^3]
   real(r8), allocatable :: levee_topsto  (:)   ! storage at levee crest, river-side [m^3]
   real(r8), allocatable :: levee_filsto  (:)   ! storage when both sides filled to crest [m^3]
   real(r8), allocatable :: levee_unprot_area (:) ! effective river-side surface area max(f_lev*A_c, A_r) [m^2]
   real(r8), allocatable :: levee_prot_h0     (:) ! elevation above bankfull where A_f_curve reaches levee_unprot_area [m]
   integer,  allocatable :: levee_prot_ilev   (:) ! first layer index where flpaccare(j) > levee_unprot_area

   ! ----- State variables -----
   real(r8), allocatable :: levsto        (:)   ! protected-side water storage [m^3]

   ! ----- Diagnostic -----
   real(r8), allocatable :: levdph        (:)   ! protected stage above bank [m], 0 if dry

   PUBLIC :: levee_unprot_area, levee_prot_h0, levee_hgt, levee_wet_areas
   PUBLIC :: levee_bashgt
   PUBLIC :: has_levee, levsto, levdph
   PUBLIC :: levee_init
   PUBLIC :: read_levee_restart
   PUBLIC :: levee_fldstg
   PUBLIC :: levee_dual_pool_diag
   PUBLIC :: levee_restore_dual_pool
   PUBLIC :: levee_apply_protected_flux
   PUBLIC :: levee_repartition_storage
   PUBLIC :: levee_visible_volume_from_stage
   PUBLIC :: levee_final

CONTAINS

   ! =========================================================================
   SUBROUTINE allocate_levee_arrays (ncell)
   ! =========================================================================

   IMPLICIT NONE

   integer, intent(in) :: ncell

      allocate (has_levee         (ncell))
      allocate (levee_frc         (ncell))
      allocate (levee_hgt         (ncell))
      allocate (levee_dst         (ncell))
      allocate (levee_bashgt      (ncell))
      allocate (levee_bassto      (ncell))
      allocate (levee_topsto      (ncell))
      allocate (levee_filsto      (ncell))
      allocate (levee_unprot_area (ncell))
      allocate (levee_prot_h0     (ncell))
      allocate (levee_prot_ilev   (ncell))
      allocate (levsto            (ncell))
      allocate (levdph            (ncell))

      has_levee         = .false.
      levee_frc         = 1._r8
      levee_hgt         = 0._r8
      levee_dst         = 0._r8
      levee_bashgt      = 0._r8
      levee_bassto      = 0._r8
      levee_topsto      = 0._r8
      levee_filsto      = 0._r8
      levee_unprot_area = 0._r8
      levee_prot_h0     = 0._r8
      levee_prot_ilev   = 1
      levsto            = 0._r8
      levdph            = 0._r8

   END SUBROUTINE allocate_levee_arrays

   ! =========================================================================
   SUBROUTINE levee_init ()
   ! =========================================================================

   USE MOD_Namelist,              only: DEF_USE_LEVEE
   USE MOD_Grid_RiverLakeNetwork, only: numucat, topo_rivlen, topo_area, &
      floodplain_curve, levee_frc_data, levee_hgt_data, lake_type
   IMPLICIT NONE

   ! Local variables
   integer  :: i, ilev, ip, nlfp
   real(r8) :: rivlen, catarea, a0, da, dh, frac
   integer  :: n_levee_resv_clash, n_no_prot_area
   integer  :: below_base

      IF (allocated(has_levee)) CALL levee_final()

      IF (.not. p_is_worker) THEN
         CALL allocate_levee_arrays (0)
         RETURN
      ENDIF

      IF (numucat <= 0) THEN
         CALL allocate_levee_arrays (0)
         RETURN
      ENDIF

      CALL allocate_levee_arrays (numucat)

      ! When LEVEE is disabled, leave arrays at the inert default state set by
      ! allocate_levee_arrays (has_levee=.false. everywhere). Downstream guards
      ! `IF (DEF_USE_LEVEE .and. has_levee(i) ...)` then short-circuit logically
      ! AND survive ifx -check bounds, since has_levee(i) is in-range and false.
      IF (.not. DEF_USE_LEVEE) RETURN

      ! --- Copy from Network data ---
      levee_frc = levee_frc_data
      levee_hgt = levee_hgt_data

      ! --- Validate ---
      DO i = 1, numucat
         IF (.not. ieee_is_finite(levee_hgt(i)) .or. .not. ieee_is_finite(levee_frc(i))) &
            CALL CoLM_stop('Nonfinite levee geometry')
         IF (levee_hgt(i) < 0._r8 .or. levee_hgt(i) >= 1.e19_r8 .or. &
             levee_frc(i) < 0._r8 .or. levee_frc(i) > 1._r8) CALL CoLM_stop('Invalid levee geometry')
         ! Input convention: zero height or no protected fraction means inactive.
         IF (levee_hgt(i) == 0._r8) levee_frc(i) = 1._r8
      ENDDO

      has_levee = (levee_frc < 1.0_r8)

      ! Bug L guard: a reservoir cell (lake_type == 2) and a leveed cell are
      ! mutually exclusive. Reservoirs use volresv as the visible-side storage
      ! and never call levee_fldstg, so any non-zero levsto on a reservoir
      ! cell would be a phantom pool that the conservation budget cannot see.
      ! If the input levee_frc dataset disagrees with the reservoir mask,
      ! force has_levee=.false. on the offending cells with a one-shot info
      ! log so the data inconsistency is visible without crashing the run.
      IF (allocated(lake_type)) THEN
         n_levee_resv_clash = 0
         DO i = 1, numucat
            IF (i > size(lake_type)) EXIT
            IF (lake_type(i) == 2 .and. has_levee(i)) THEN
               has_levee(i) = .false.
               levee_frc(i) = 1._r8
               levee_hgt(i) = 0._r8
               levsto(i) = 0._r8
               levdph(i) = 0._r8
               n_levee_resv_clash = n_levee_resv_clash + 1
            ENDIF
         ENDDO
         IF (n_levee_resv_clash > 0) THEN
            write(*,'(A,I0,A,I0,A)') &
               'INFO levee_init: forced has_levee=.false. on ', &
               n_levee_resv_clash, ' of ', numucat, &
               ' cells where lake_type==2 (reservoir) and levee_frc<1 collide; check input levee_frc / dam_seq consistency.'
         ENDIF
      ENDIF

      ! --- Derive parameters for levee cells directly from the unified
      ! floodplain_curve (Scheme C, Path C1) so Case 1 and Case 4 match CTL
      ! identically with zero curve duplication. ---
      below_base = 0
      n_no_prot_area = 0
      DO i = 1, numucat
         IF (.not. has_levee(i)) CYCLE

         nlfp    = floodplain_curve(i)%nlfp
         rivlen  = topo_rivlen(i)
         catarea = topo_area(i)

         IF (rivlen <= 0._r8 .or. nlfp <= 0 .or. catarea <= 0._r8) CALL CoLM_stop('Invalid levee support')

         levee_unprot_area(i) = MAX(levee_frc(i) * catarea, MAX(floodplain_curve(i)%rivare, 0._r8))
         IF (levee_unprot_area(i) >= catarea) THEN
            ! No protected area remains once the river-side footprint reaches catarea.
            has_levee(i)         = .false.
            levee_frc(i)         = 1._r8
            levee_hgt(i)         = 0._r8
            levee_unprot_area(i) = catarea
            levsto(i)            = 0._r8
            levdph(i)            = 0._r8
            n_no_prot_area       = n_no_prot_area + 1
            CYCLE
         ENDIF

         levee_dst(i) = levee_frc(i) * (catarea / rivlen)

         ! Levee base height on the hypsometric curve
         ilev = MIN(MAX(INT(levee_frc(i) * nlfp) + 1, 1), nlfp)
         a0   = floodplain_curve(i)%flpaccare(ilev-1)
         da   = floodplain_curve(i)%flparea(ilev)
         dh   = MAX(floodplain_curve(i)%flphgt(ilev) - floodplain_curve(i)%flphgt(ilev-1), 0._r8)
         IF (da > 0._r8) THEN
            frac = MIN(MAX((levee_frc(i) * catarea - a0) / da, 0._r8), 1._r8)
         ELSE
            frac = 0._r8
         ENDIF
         levee_bashgt(i) = floodplain_curve(i)%flphgt(ilev-1) + frac * dh

         ! Ensure levee crest >= base
         ! C1 treats a crest below local terrain as zero exposed barrier.
         IF (levee_hgt(i) < levee_bashgt(i)) below_base = below_base + 1
         levee_hgt(i) = MAX(levee_hgt(i), levee_bashgt(i))

         ! Height above bankfull where A_f_curve(z) reaches levee_unprot_area(i).
         ! Equals levee_bashgt(i) when f_lev*A_c >= A_r, and lies above it when
         ! f_lev*A_c < A_r (protecting exact continuity of Case 3).
         IF (levee_unprot_area(i) >= floodplain_curve(i)%flpaccare(nlfp)) THEN
            levee_prot_ilev(i) = nlfp + 1
            levee_prot_h0(i)   = floodplain_curve(i)%flphgt(nlfp)
         ELSE
            ip = 1
            DO WHILE (ip < nlfp)
               IF (floodplain_curve(i)%flpaccare(ip) <= levee_unprot_area(i)) THEN
                  ip = ip + 1
               ELSE
                  EXIT
               ENDIF
            ENDDO
            levee_prot_ilev(i) = ip
            a0 = floodplain_curve(i)%flpaccare(ip-1)
            da = floodplain_curve(i)%flparea(ip)
            dh = MAX(floodplain_curve(i)%flphgt(ip) - floodplain_curve(i)%flphgt(ip-1), 0._r8)
            IF (da > 0._r8) THEN
               frac = MIN(MAX((levee_unprot_area(i) - a0) / da, 0._r8), 1._r8)
            ELSE
               frac = 0._r8
            ENDIF
            levee_prot_h0(i) = floodplain_curve(i)%flphgt(ip-1) + frac * dh
         ENDIF

         ! Storage thresholds derived directly from the unified curve
         levee_bassto(i) = floodplain_curve(i)%volume(floodplain_curve(i)%rivhgt + levee_bashgt(i))
         levee_topsto(i) = levee_bassto(i) + levee_unprot_area(i) * (levee_hgt(i) - levee_bashgt(i))
         levee_filsto(i) = floodplain_curve(i)%volume(floodplain_curve(i)%rivhgt + levee_hgt(i))

         ! Ensure monotonicity: bassto <= topsto <= filsto
         IF (levee_filsto(i) < levee_topsto(i) - 64._r8*epsilon(1._r8)*levee_topsto(i)) &
            CALL CoLM_stop('C1 crest storage smaller than river-side storage')
         ! At/below h0 the protected integral is identically zero.
         IF (levee_hgt(i) <= levee_prot_h0(i)) levee_filsto(i) = levee_topsto(i)
         levee_filsto(i) = MAX(levee_filsto(i), levee_topsto(i))

      ENDDO

      IF (n_no_prot_area > 0) write(*,'(A,I0,A,I0,A)') &
         'INFO levee_init: disabled levee on ', n_no_prot_area, ' of ', numucat, &
         ' cell(s) where max(levee_frc*topo_area, rivare) >= topo_area.'
      IF (below_base > 0) write(*,*) 'C1 worker: crests below terrain (zero exposed height): ', below_base
   END SUBROUTINE levee_init


   ! =========================================================================
   SUBROUTINE levee_wet_areas (i, depth, p, stage, river_wet, protected_wet, mean_depth)
   ! Topographic footprints [m2], not hydraulic storage derivatives.
   USE MOD_Grid_RiverLakeNetwork, only: floodplain_curve
   integer, intent(in) :: i
   real(r8), intent(in) :: depth, p, stage
   real(r8), intent(out) :: river_wet, protected_wet
   real(r8), intent(out), optional :: mean_depth

      river_wet = floodplain_curve(i)%floodarea(depth)
      protected_wet = 0._r8
      IF (has_levee(i)) THEN
         river_wet = min(river_wet, levee_unprot_area(i))
         IF (p > 0._r8) protected_wet = max(0._r8, &
            floodplain_curve(i)%floodarea(floodplain_curve(i)%rivhgt + stage) - levee_unprot_area(i))
      ENDIF
      IF (present(mean_depth)) THEN
         mean_depth = 0._r8
         IF (protected_wet > 0._r8) mean_depth = p / protected_wet
      ENDIF
   END SUBROUTINE levee_wet_areas


   ! =========================================================================
   FUNCTION levee_river_stage_from_vol (i, vol_visible) RESULT(wdsrf)
   ! River + unprotected-side water depth [m] for an independent visible pool.
   USE MOD_Grid_RiverLakeNetwork, only: floodplain_curve
   IMPLICIT NONE

   integer,  intent(in) :: i
   real(r8), intent(in) :: vol_visible
   real(r8)             :: wdsrf
   real(r8)             :: v_eff

      v_eff = MAX(vol_visible, 0._r8)
      IF (.not. has_levee(i) .or. v_eff <= levee_bassto(i)) THEN
         wdsrf = floodplain_curve(i)%depth(v_eff)
      ELSE
         wdsrf = floodplain_curve(i)%rivhgt + levee_bashgt(i) &
            + (v_eff - levee_bassto(i)) / levee_unprot_area(i)
      ENDIF

   END FUNCTION levee_river_stage_from_vol


   ! =========================================================================
   FUNCTION levee_protected_stage_from_vol (i, vol_prot) RESULT(stage_prot)
   ! Protected-side water stage above bankfull [m] for storage vol_prot [m^3],
   ! inverting A_prot(z) = max(A_f_curve(z) - levee_unprot_area(i), 0).
   ! Intentionally unclamped above levee_hgt so Case C / apply_protected_flux
   ! remain exact before spillback.
   USE MOD_Grid_RiverLakeNetwork, only: floodplain_curve
   IMPLICIT NONE

   integer,  intent(in) :: i
   real(r8), intent(in) :: vol_prot
   real(r8)             :: stage_prot

   real(r8) :: v_rem, z_lo, z_hi, dh, a_prot_lo, a_prot_hi, dv_layer
   real(r8) :: da_seg, slope_a, denom, dz, a_prot_top
   integer  :: j, nlfp
   logical  :: found_layer

      IF (vol_prot <= 0._r8) THEN
         stage_prot = 0._r8
         RETURN
      ENDIF

      nlfp        = floodplain_curve(i)%nlfp
      v_rem       = vol_prot
      z_lo        = levee_prot_h0(i)
      a_prot_lo   = 0._r8
      j           = levee_prot_ilev(i)
      found_layer = .false.
      stage_prot  = levee_prot_h0(i)

      DO WHILE (j <= nlfp)
         z_hi      = floodplain_curve(i)%flphgt(j)
         dh        = MAX(z_hi - z_lo, 0._r8)
         a_prot_hi = MAX(floodplain_curve(i)%flpaccare(j) - levee_unprot_area(i), 0._r8)
         dv_layer  = 0.5_r8 * (a_prot_lo + a_prot_hi) * dh
         IF (v_rem <= dv_layer .and. (dh > 0._r8 .or. v_rem <= 0._r8)) THEN
            da_seg = MAX(a_prot_hi - a_prot_lo, 0._r8)
            IF (v_rem <= 0._r8 .or. dh <= 0._r8) THEN
               dz = 0._r8
            ELSEIF (da_seg > 0._r8) THEN
               slope_a = da_seg / dh
               denom   = a_prot_lo + SQRT(MAX(a_prot_lo*a_prot_lo + 2._r8 * slope_a * v_rem, 0._r8))
               IF (denom > 0._r8) THEN
                  dz = 2._r8 * v_rem / denom
               ELSE
                  dz = 0._r8
               ENDIF
            ELSEIF (a_prot_lo > 0._r8) THEN
               dz = v_rem / a_prot_lo
            ELSE
               dz = 0._r8
            ENDIF
            stage_prot  = z_lo + dz
            found_layer = .true.
            EXIT
         ENDIF
         v_rem     = MAX(v_rem - dv_layer, 0._r8)
         z_lo      = z_hi
         a_prot_lo = a_prot_hi
         j         = j + 1
      ENDDO

      IF (.not. found_layer) THEN
         a_prot_top = MAX(floodplain_curve(i)%flpaccare(nlfp) - levee_unprot_area(i), 0._r8)
         IF (a_prot_top > 0._r8) THEN
            stage_prot = floodplain_curve(i)%flphgt(nlfp) + v_rem / a_prot_top
         ELSE
            stage_prot = levee_hgt(i)
         ENDIF
      ENDIF

      stage_prot = MAX(stage_prot, levee_prot_h0(i))

   END FUNCTION levee_protected_stage_from_vol


   ! =========================================================================
   FUNCTION levee_protected_vol_from_stage (i, stage_prot) RESULT(vol_prot)
   ! Exact forward integral of A_prot(z) = max(A_f_curve(z) - levee_unprot_area(i), 0)
   ! from levee_prot_h0(i) to stage_prot [m^3].
   USE MOD_Grid_RiverLakeNetwork, only: floodplain_curve
   IMPLICIT NONE

   integer,  intent(in) :: i
   real(r8), intent(in) :: stage_prot
   real(r8)             :: vol_prot

   real(r8) :: z_lo, z_hi, dh, a_prot_lo, a_prot_hi, frac, a_top, a_prot_top
   integer  :: j, nlfp

      vol_prot = 0._r8
      IF (stage_prot <= levee_prot_h0(i)) RETURN

      nlfp      = floodplain_curve(i)%nlfp
      z_lo      = levee_prot_h0(i)
      a_prot_lo = 0._r8
      j         = levee_prot_ilev(i)

      DO WHILE (j <= nlfp)
         z_hi      = floodplain_curve(i)%flphgt(j)
         dh        = MAX(z_hi - z_lo, 0._r8)
         a_prot_hi = MAX(floodplain_curve(i)%flpaccare(j) - levee_unprot_area(i), 0._r8)
         IF (dh <= 0._r8) THEN
            z_lo      = z_hi
            a_prot_lo = a_prot_hi
            j         = j + 1
            CYCLE
         ENDIF
         IF (stage_prot <= z_hi) THEN
            frac     = (stage_prot - z_lo) / dh
            a_top    = a_prot_lo + frac * (a_prot_hi - a_prot_lo)
            vol_prot = vol_prot + 0.5_r8 * (a_prot_lo + a_top) * (stage_prot - z_lo)
            RETURN
         ENDIF
         vol_prot  = vol_prot + 0.5_r8 * (a_prot_lo + a_prot_hi) * dh
         z_lo      = z_hi
         a_prot_lo = a_prot_hi
         j         = j + 1
      ENDDO

      a_prot_top = MAX(floodplain_curve(i)%flpaccare(nlfp) - levee_unprot_area(i), 0._r8)
      IF (a_prot_top > 0._r8 .and. stage_prot > z_lo) THEN
         vol_prot = vol_prot + a_prot_top * (stage_prot - z_lo)
      ENDIF

   END FUNCTION levee_protected_vol_from_stage


   ! =========================================================================
   SUBROUTINE levee_fldstg (i, vol_total, wdsrf, levsto_out, levdph_out, fldfrc)
   ! Single-pool equilibrium partitioner (used only for one-time non-levee to
   ! levee spinup activation and Case A submerged restart validation, not for
   ! routine dual-pool substep updates).
   ! =========================================================================

   USE MOD_Grid_RiverLakeNetwork, only: topo_area, floodplain_curve
   IMPLICIT NONE

   integer,  intent(in)  :: i           ! unit catchment index
   real(r8), intent(in)  :: vol_total   ! total water volume [m^3]
   real(r8), intent(out) :: wdsrf       ! water depth for river+unprotected side [m]
   real(r8), intent(out) :: levsto_out  ! protected-side storage [m^3]
   real(r8), intent(out) :: levdph_out  ! protected stage above bank [m], 0 if dry
   real(r8), intent(out) :: fldfrc      ! flooded fraction of floodplain [0-1]

   ! Local variables
   real(r8) :: rivstomax, flddph
   real(r8) :: river_wet, protected_wet
   real(r8) :: visible_volume, partition_tol

      rivstomax = floodplain_curve(i)%rivstomax

      ! --- No levee: standard behavior ---
      IF (.not. has_levee(i)) THEN
         wdsrf      = floodplain_curve(i)%depth(vol_total)
         levsto_out = 0._r8
         levdph_out = 0._r8
         fldfrc = floodplain_curve(i)%floodarea(wdsrf) / topo_area(i)
         RETURN
      ENDIF

      IF (vol_total <= rivstomax) THEN
         !--- Case 0: water only in river channel ---
         wdsrf      = floodplain_curve(i)%depth(vol_total)
         levsto_out = 0._r8
         levdph_out = 0._r8

      ELSE IF (vol_total < levee_bassto(i)) THEN
         !--- Case 1: water below levee base, exact CTL curve (Zhao et al., 2025) ---
         wdsrf      = floodplain_curve(i)%depth(vol_total)
         levsto_out = 0._r8
         levdph_out = 0._r8

      ELSE IF (vol_total < levee_topsto(i)) THEN
         !--- Case 2: water between levee base and crest, river-side only ---
         flddph = levee_bashgt(i) + (vol_total - levee_bassto(i)) / levee_unprot_area(i)
         wdsrf      = floodplain_curve(i)%rivhgt + flddph
         levsto_out = 0._r8
         levdph_out = 0._r8

      ELSE IF (vol_total < levee_filsto(i)) THEN
         !--- Case 3: levee overtopping, river-side pinned at crest, protected side filling ---
         wdsrf      = floodplain_curve(i)%rivhgt + levee_hgt(i)
         levsto_out = MAX(vol_total - levee_topsto(i), 0._r8)

         levdph_out = levee_protected_stage_from_vol(i, levsto_out)
         levdph_out = MIN(MAX(levdph_out, levee_prot_h0(i)), levee_hgt(i))

      ELSE
         !--- Case 4: water above levee crest, exact CTL curve ---
         wdsrf      = floodplain_curve(i)%depth(vol_total)
         flddph     = MAX(wdsrf - floodplain_curve(i)%rivhgt, 0._r8)
         levdph_out = flddph

         visible_volume = levee_topsto(i) + levee_unprot_area(i) * MAX(flddph - levee_hgt(i), 0._r8)
         ! A crest below h0 has no Case 3. Avoid a spurious pool from subtraction.
         IF (levee_unprot_area(i) >= topo_area(i) .or. flddph <= levee_prot_h0(i)) THEN
            levsto_out = 0._r8
         ELSE
            levsto_out = MAX(vol_total - visible_volume, 0._r8)
         ENDIF
      ENDIF

      IF (levsto_out == 0._r8) levdph_out = 0._r8
      CALL levee_wet_areas(i, wdsrf, levsto_out, levdph_out, river_wet, protected_wet)
      fldfrc = (river_wet + protected_wet) / topo_area(i)

#if (defined CoLMDEBUG)
      ! Debug invariant checks for the levee storage partition:
      ! visible_volume + levsto_out == vol_total by construction, with
      ! non-negative partitions and bounded flood fraction.
      visible_volume = vol_total - levsto_out
      partition_tol = max(1._r8, abs(vol_total)) * 1.e-9_r8
      IF (visible_volume < -partition_tol .or. levsto_out < -partition_tol .or. &
          fldfrc < -1.e-9_r8 .or. fldfrc > 1._r8 + 1.e-9_r8 .or. &
          wdsrf < -1.e-9_r8 .or. levdph_out < -1.e-9_r8) THEN
         write(*,'(A,I0,6(A,ES13.5))') 'ERROR levee_fldstg invariant: i=', i, &
            ' vol_total=', vol_total, ' visible=', visible_volume, &
            ' levsto=', levsto_out, ' wdsrf=', wdsrf, &
            ' levdph=', levdph_out, ' fldfrc=', fldfrc
         CALL CoLM_stop()
      ENDIF
#endif

   END SUBROUTINE levee_fldstg


   ! =========================================================================
   SUBROUTINE levee_dual_pool_diag (i, visible_volume, protected_volume, &
      wdsrf, levdph_out, fldfrc)
   ! Read-only diagnostic for independent dual-pool (V, P) inventories.
   ! Computes river stage, protected stage, and combined wet-area fraction
   ! without merging or mutating visible_volume, protected_volume, levsto, or
   ! levdph (safe to call from FloodFeedback publishing and diagnostics).
   USE MOD_Grid_RiverLakeNetwork, only: topo_area, floodplain_curve
   IMPLICIT NONE

   integer,  intent(in)  :: i
   real(r8), intent(in)  :: visible_volume
   real(r8), intent(in)  :: protected_volume
   real(r8), intent(out) :: wdsrf
   real(r8), intent(out) :: levdph_out
   real(r8), intent(out) :: fldfrc

   real(r8) :: v_eff, p_eff, river_wet, protected_wet

      v_eff = MAX(visible_volume, 0._r8)
      p_eff = MAX(protected_volume, 0._r8)

      IF (.not. has_levee(i)) THEN
         wdsrf      = floodplain_curve(i)%depth(v_eff)
         levdph_out = 0._r8
         fldfrc     = floodplain_curve(i)%floodarea(wdsrf) / topo_area(i)
         RETURN
      ENDIF

      IF (v_eff + p_eff >= levee_filsto(i)) THEN
         wdsrf = floodplain_curve(i)%depth(v_eff + p_eff)
         IF (p_eff > 0._r8) THEN
            levdph_out = MAX(wdsrf - floodplain_curve(i)%rivhgt, 0._r8)
         ELSE
            levdph_out = 0._r8
         ENDIF
      ELSE
         wdsrf      = levee_river_stage_from_vol(i, MIN(v_eff, levee_topsto(i)))
         levdph_out = levee_protected_stage_from_vol(i, p_eff)
      ENDIF

      CALL levee_wet_areas(i, wdsrf, p_eff, levdph_out, river_wet, protected_wet)
      fldfrc = (river_wet + protected_wet) / topo_area(i)

   END SUBROUTINE levee_dual_pool_diag


   ! =========================================================================
   SUBROUTINE levee_restore_dual_pool (i, visible_volume, protected_volume, &
      restart_levee_enabled, wdsrf, levdph_out, fldfrc)
   ! Validate and diagnose dual-pool inventories during restart restoration.
   ! - Same-mode levee restart (restart_levee_enabled=.true.): preserves
   !   non-equilibrium (V, P) inventories verbatim; checks exact submerged
   !   partition above levee_filsto and crest capacity bounds below it.
   ! - First activation of L from a non-L seed: performs a single equilibrium
   !   partition via levee_fldstg so V and P start consistent with total mass.
   USE MOD_Grid_RiverLakeNetwork, only: topo_area, floodplain_curve
   IMPLICIT NONE

   integer,  intent(in)    :: i
   real(r8), intent(inout) :: visible_volume
   real(r8), intent(inout) :: protected_volume
   logical,  intent(in)    :: restart_levee_enabled
   real(r8), intent(out)   :: wdsrf
   real(r8), intent(out)   :: levdph_out
   real(r8), intent(out)   :: fldfrc

   real(r8) :: vol_total, tol, p_crest, p_sub, river_wet, protected_wet

      IF (.not. has_levee(i)) THEN
         wdsrf            = floodplain_curve(i)%depth(visible_volume)
         protected_volume = 0._r8
         levdph_out       = 0._r8
         fldfrc           = floodplain_curve(i)%floodarea(wdsrf) / topo_area(i)
         RETURN
      ENDIF

      vol_total = visible_volume + protected_volume
      tol       = 1.e-10_r8 * MAX(1._r8, vol_total)
      p_crest   = MAX(levee_filsto(i) - levee_topsto(i), 0._r8)

      IF (restart_levee_enabled) THEN
         IF (vol_total >= levee_filsto(i)) THEN
            CALL levee_fldstg(i, vol_total, wdsrf, p_sub, levdph_out, fldfrc)
            IF (ABS(p_sub - protected_volume) > tol) &
               CALL CoLM_stop('Dual-pool restart submerged pools disagree with levee geometry')
            IF (protected_volume <= 0._r8) levdph_out = 0._r8
            CALL levee_wet_areas(i, wdsrf, protected_volume, levdph_out, river_wet, protected_wet)
            fldfrc = (river_wet + protected_wet) / topo_area(i)
         ELSE
            IF (visible_volume > levee_topsto(i) + tol .or. protected_volume > p_crest + tol) &
               CALL CoLM_stop('Dual-pool restart pools exceed levee crest capacity')
            CALL levee_dual_pool_diag(i, visible_volume, protected_volume, &
               wdsrf, levdph_out, fldfrc)
         ENDIF
      ELSE
         CALL levee_fldstg(i, vol_total, wdsrf, protected_volume, levdph_out, fldfrc)
         visible_volume = vol_total - protected_volume
      ENDIF

   END SUBROUTINE levee_restore_dual_pool


   ! =========================================================================
   SUBROUTINE levee_apply_protected_flux (i, protected_hflux, dt, clipped_volume)
   ! =========================================================================

   IMPLICIT NONE

   integer,  intent(in)  :: i
   real(r8), intent(in)  :: protected_hflux
   real(r8), intent(in)  :: dt
   real(r8), intent(out), optional :: clipped_volume

   real(r8) :: protected_raw, clip_tol

      IF (present(clipped_volume)) clipped_volume = 0._r8
      IF (.not. allocated(levsto)) RETURN
      IF (i < 1 .or. i > size(levsto)) RETURN
      IF (dt <= 0._r8) RETURN

      protected_raw = levsto(i) - protected_hflux * dt
      IF (present(clipped_volume)) THEN
         IF (protected_raw < 0._r8) clipped_volume = -protected_raw
      ENDIF
      clip_tol = max(1._r8, abs(levsto(i)), abs(protected_hflux * dt)) * 1.e-10_r8
      IF (protected_raw < 0._r8 .and. -protected_raw <= clip_tol) THEN
         protected_raw = 0._r8
         IF (present(clipped_volume)) clipped_volume = 0._r8
      ENDIF
      levsto(i) = max(protected_raw, 0._r8)
      IF (allocated(levdph) .and. i <= size(levdph)) THEN
         IF (allocated(has_levee) .and. i <= size(has_levee) .and. has_levee(i) .and. levsto(i) > 0._r8) THEN
            levdph(i) = levee_protected_stage_from_vol(i, levsto(i))
         ELSE
            levdph(i) = 0._r8
         ENDIF
      ENDIF

   END SUBROUTINE levee_apply_protected_flux


   ! =========================================================================
   SUBROUTINE levee_repartition_storage (i, visible_volume, wdsrf, fldfrc, &
      vis_vol_bef, levsto_bef, dt)
   ! Independent dual-pool levee exchange with one-way gravity flap-gate /
   ! culvert drainage across four physical regimes:
   !   Case A (V + P >= filsto): fully submerged above crest; water surface is
   !     flat and matches CTL free curve identically.
   !   Case B (V + P < filsto, V > topsto): river-side overtopping spills
   !     excess (V - topsto) into P; z_v = h_lev >= z_p so flap gate is closed.
   !   Case C (V + P < filsto, P > p_crest): protected-side overtopping spills
   !     excess (P - p_crest) back into V before evaluating Case D (also
   !     handles degenerate crests where p_crest == 0).
   !   Case D (un-overtopped, V <= topsto, P <= p_crest): stages z_v and z_p
   !     evolve independently. When z_v >= z_p the flap gate stays closed
   !     (dp = 0), preventing uphill siphoning (L x B fix). When z_v < z_p,
   !     P > 0, dt > 0, and DEF_LEVEE_DRAIN_TAU > 0, gravity drainage relaxes
   !     P -> V exponentially with timescale tau toward the equal-stage
   !     equilibrium (z_v == z_p).
   !
   ! Omitting dt (or dt <= 0) resolves overtopping/submergence and refreshes
   ! stages without draining (used at runoff admission and flood-feedback
   ! debit). DEF_LEVEE_DRAIN_TAU <= 0 disables drainage (pure closed dual-pool).
   ! =========================================================================

   USE MOD_Namelist,              only: DEF_LEVEE_DRAIN_TAU
   USE MOD_Grid_RiverLakeNetwork, only: topo_area, floodplain_curve
   IMPLICIT NONE

   integer,  intent(in)    :: i
   real(r8), intent(inout) :: visible_volume
   real(r8), intent(out)   :: wdsrf
   real(r8), intent(out)   :: fldfrc
   real(r8), intent(out), optional :: vis_vol_bef
   real(r8), intent(out), optional :: levsto_bef
   real(r8), intent(in),  optional :: dt

   real(r8) :: vol_total, v_cur, p_cur, topsto, filsto, p_crest, rivhgt
   real(r8) :: flddph, vis_new, p_new, z_v, z_p, dt_step, tau
   real(r8) :: wdsrf_eq, z_eq, p_eq, dp_max, x, frac_drain, dp
   real(r8) :: river_wet, protected_wet
#ifdef CoLMDEBUG
   real(r8) :: partition_tol
#endif

      IF (present(vis_vol_bef)) vis_vol_bef = visible_volume
      IF (present(levsto_bef))  levsto_bef  = levsto(i)

      IF (.not. has_levee(i)) THEN
         wdsrf     = floodplain_curve(i)%depth(visible_volume)
         levsto(i) = 0._r8
         levdph(i) = 0._r8
         fldfrc    = floodplain_curve(i)%floodarea(wdsrf) / topo_area(i)
         RETURN
      ENDIF

      v_cur     = MAX(visible_volume, 0._r8)
      p_cur     = MAX(levsto(i), 0._r8)
      vol_total = v_cur + p_cur
      topsto    = levee_topsto(i)
      filsto    = levee_filsto(i)
      p_crest   = MAX(filsto - topsto, 0._r8)
      rivhgt    = floodplain_curve(i)%rivhgt
      dt_step   = 0._r8
      IF (present(dt)) dt_step = MAX(dt, 0._r8)
      tau       = DEF_LEVEE_DRAIN_TAU
      dp        = 0._r8

      IF (vol_total >= filsto) THEN
         !--- Case A: Full submergence above levee crest (matches CTL) ---
         wdsrf   = floodplain_curve(i)%depth(vol_total)
         flddph  = MAX(wdsrf - rivhgt, 0._r8)
         vis_new = topsto + levee_unprot_area(i) * MAX(flddph - levee_hgt(i), 0._r8)
         IF (levee_unprot_area(i) >= topo_area(i) .or. flddph <= levee_prot_h0(i)) THEN
            p_new = 0._r8
         ELSE
            p_new = MAX(vol_total - vis_new, 0._r8)
         ENDIF
         v_cur     = vol_total - p_new
         p_cur     = p_new
         IF (p_cur > 0._r8) THEN
            levdph(i) = flddph
         ELSE
            levdph(i) = 0._r8
         ENDIF

      ELSE IF (v_cur > topsto) THEN
         !--- Case B: River-side overtopping into protected side (z_v = h_lev >= z_p) ---
         p_cur     = MAX(vol_total - topsto, 0._r8)
         v_cur     = vol_total - p_cur
         wdsrf     = rivhgt + levee_hgt(i)
         levdph(i) = levee_protected_stage_from_vol(i, p_cur)

      ELSE
         !--- Case C: Protected-side overtopping back into river ---
         IF (p_cur > p_crest) THEN
            p_cur = p_crest
            v_cur = MAX(vol_total - p_cur, 0._r8)
         ENDIF

         !--- Case D: Un-overtopped dual-pool + one-way gravity flap-gate ---
         wdsrf = levee_river_stage_from_vol(i, v_cur)
         z_v   = wdsrf - rivhgt
         z_p   = levee_protected_stage_from_vol(i, p_cur)

         IF (p_cur > 0._r8 .and. z_v < z_p .and. dt_step > 0._r8 .and. tau > 0._r8) THEN
            ! Exact equal-stage equilibrium without iteration: Scheme C ensures
            ! V_riv(z) + P_prot(z) == S_free(rivhgt + z) identically for z <= h_lev,
            ! so z_eq from the free curve gives the exact P_eq and guarantees
            ! zero overshoot (z_v_new <= z_p_new) for any dt and tau.
            wdsrf_eq = floodplain_curve(i)%depth(vol_total)
            z_eq     = wdsrf_eq - rivhgt
            p_eq     = levee_protected_vol_from_stage(i, z_eq)
            dp_max   = MAX(p_cur - p_eq, 0._r8)
            IF (dp_max > 0._r8) THEN
               x = dt_step / tau
               IF (x >= 50._r8) THEN
                  ! Avoid EXP(-x) underflow / denormals; snap to full equilibrium.
                  frac_drain = 1._r8
               ELSEIF (x < 1.e-8_r8) THEN
                  ! 2nd-order Taylor expansion avoids cancellation in 1 - EXP(-x).
                  frac_drain = x * (1._r8 - 0.5_r8 * x)
               ELSE
                  frac_drain = 1._r8 - EXP(-x)
               ENDIF
               ! Cap by P and river-side headroom below crest for mass & crest bounds.
               dp = MIN(dp_max * frac_drain, p_cur, MAX(topsto - v_cur, 0._r8))
               ! Snap subnormal tail to 0 only when draining toward a dry protected pool.
               IF (p_eq == 0._r8 .and. dp > 0._r8 .and. (p_cur - dp) < 1.e-30_r8) dp = p_cur
               IF (dp > 0._r8) THEN
                  v_cur = v_cur + dp
                  p_cur = p_cur - dp
                  wdsrf = levee_river_stage_from_vol(i, v_cur)
                  z_p   = levee_protected_stage_from_vol(i, p_cur)
               ENDIF
            ENDIF
         ENDIF
         levdph(i) = z_p
      ENDIF

      visible_volume = v_cur
      levsto(i)      = p_cur
      IF (levsto(i) == 0._r8) levdph(i) = 0._r8

      CALL levee_wet_areas(i, wdsrf, levsto(i), levdph(i), river_wet, protected_wet)
      fldfrc = (river_wet + protected_wet) / topo_area(i)

#ifdef CoLMDEBUG
      partition_tol = max(1._r8, abs(vol_total)) * 1.e-9_r8
      IF (abs((visible_volume + levsto(i)) - vol_total) > partition_tol .or. &
          visible_volume < -partition_tol .or. levsto(i) < -partition_tol .or. &
          fldfrc < -1.e-9_r8 .or. fldfrc > 1._r8 + 1.e-9_r8 .or. &
          wdsrf < -1.e-9_r8 .or. levdph(i) < -1.e-9_r8) THEN
         write(*,'(A,I0,6(A,ES13.5))') 'ERROR levee_repartition_storage invariant: i=', i, &
            ' vol_total=', vol_total, ' visible=', visible_volume, &
            ' levsto=', levsto(i), ' wdsrf=', wdsrf, &
            ' levdph=', levdph(i), ' fldfrc=', fldfrc
         CALL CoLM_stop()
      ENDIF
      IF (dp > 0._r8 .and. levsto(i) > 0._r8) THEN
         IF ((wdsrf - rivhgt) > levdph(i) + 1.e-6_r8) THEN
            write(*,'(A,I0,2(A,ES13.5))') 'ERROR levee_repartition_storage flap-gate overshoot: i=', i, &
               ' z_v=', wdsrf - rivhgt, ' z_p=', levdph(i)
            CALL CoLM_stop()
         ENDIF
      ENDIF
#endif

   END SUBROUTINE levee_repartition_storage


   ! =========================================================================
   FUNCTION levee_visible_volume_from_stage (i, wdsrf, levsto_in) RESULT(visible_volume)
   ! =========================================================================

   USE MOD_Grid_RiverLakeNetwork, only: floodplain_curve
   IMPLICIT NONE

   integer,  intent(in) :: i
   real(r8), intent(in) :: wdsrf
   real(r8), intent(in) :: levsto_in
   real(r8)             :: visible_volume

   real(r8) :: flddph

      IF (.not. allocated(has_levee)) THEN
         visible_volume = floodplain_curve(i)%volume(wdsrf)
         RETURN
      ENDIF

      IF (i < 1 .or. i > size(has_levee) .or. .not. has_levee(i)) THEN
         visible_volume = floodplain_curve(i)%volume(wdsrf)
         RETURN
      ENDIF

      flddph = wdsrf - floodplain_curve(i)%rivhgt

      IF (flddph <= levee_bashgt(i)) THEN
         visible_volume = floodplain_curve(i)%volume(wdsrf)
      ELSEIF (flddph <= levee_hgt(i) + 1.e-6_r8) THEN
         visible_volume = levee_bassto(i) + levee_unprot_area(i) &
            * MAX(flddph - levee_bashgt(i), 0._r8)
      ELSE
         visible_volume = floodplain_curve(i)%volume(wdsrf) - MAX(levsto_in, 0._r8)
      ENDIF

      visible_volume = MAX(visible_volume, 0._r8)

   END FUNCTION levee_visible_volume_from_stage


   ! =========================================================================
   SUBROUTINE read_levee_restart (file_restart, restart_transaction_validated_in, &
      restart_feature_manifest_present_in, restart_levee_enabled_in, fold_protected_to_visible, &
      volwater_ucat_io, volwater_ucat_valid_io, wdsrf_ucat_in, storage_folded_out)
   ! =========================================================================
   ! Read levee state from restart file. Called AFTER levee_init() so that
   ! levsto is already allocated. If the current run disables levees globally
   ! or at an individual cell, fold restart protected storage into the
   ! TimeVars-owned visible routing volume before clearing that compartment.
   ! =========================================================================

   USE MOD_NetCDFSerial,        only: ncio_var_exist
   USE MOD_Vector_ReadWrite
   USE MOD_Grid_RiverLakeNetwork, only: numucat, totalnumucat, ucat_data_address, floodplain_curve, lake_type
   IMPLICIT NONE

   character(len=*), intent(in) :: file_restart
   logical,  intent(in) :: restart_transaction_validated_in
   logical,  intent(in) :: restart_feature_manifest_present_in
   logical,  intent(in) :: restart_levee_enabled_in
   logical,  intent(in),    optional :: fold_protected_to_visible
   real(r8), allocatable, intent(inout), optional :: volwater_ucat_io(:)
   logical,  intent(inout), optional :: volwater_ucat_valid_io
   real(r8), allocatable, intent(in), optional :: wdsrf_ucat_in(:)
   logical, intent(out), optional :: storage_folded_out(:)
   integer :: has_restart_var(3)
   integer :: i, n_folded_cells
   logical :: do_fold, fold_failed, fold_this_cell, invalid_restart, legacy_fold_failed, &
      reservoir_fold_failed, visible_volume_ready, visible_volume_preloaded, &
      strict_levee_restart
   real(r8) :: folded_volume

      IF (present(storage_folded_out)) storage_folded_out = .false.

      IF (.not. restart_transaction_validated_in) THEN
         CALL CoLM_stop ('read_levee_restart requires validated transaction context')
      ENDIF

      ! NOTE: vector_read_and_scatter contains mpi_barrier(p_comm_glb),
      ! so ALL processes must participate. Never early-return for non-workers.
      has_restart_var = 0
      visible_volume_preloaded = .false.
      IF (present(volwater_ucat_valid_io)) visible_volume_preloaded = volwater_ucat_valid_io
      IF (p_is_master) THEN
         IF (ncio_var_exist(file_restart, 'levsto', readflag = .false.)) has_restart_var(1) = 1
         IF (visible_volume_preloaded) THEN
            ! TimeVars has already read and scattered this field.  Reuse it
            ! instead of reopening NetCDF and repeating the collective scatter.
            has_restart_var(2) = 1
            has_restart_var(3) = 1
         ELSEIF (ncio_var_exist(file_restart, 'volwater_ucat', readflag = .false.)) THEN
            has_restart_var(2) = 1
         ENDIF
      ENDIF
#ifdef USEMPI
      CALL mpi_bcast (has_restart_var, 3, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
#endif
      visible_volume_preloaded = has_restart_var(3) == 1

      strict_levee_restart = restart_feature_manifest_present_in .and. restart_levee_enabled_in
      IF (restart_feature_manifest_present_in) THEN
         IF (strict_levee_restart .and. totalnumucat > 0 .and. has_restart_var(1) == 0) THEN
            CALL CoLM_stop ('GridRiverLake restart declares levee enabled but levsto is missing')
         ENDIF
         IF (.not. restart_levee_enabled_in) has_restart_var(1) = 0
      ENDIF

      IF (has_restart_var(1) == 1) THEN
         CALL vector_read_and_scatter (file_restart, levsto, numucat, 'levsto', ucat_data_address)
      ENDIF

      invalid_restart = .false.
      IF (has_restart_var(1) == 1 .and. p_is_worker .and. allocated(levsto)) THEN
         DO i = 1, size(levsto)
            IF (.not. ieee_is_finite(levsto(i))) THEN
               invalid_restart = .true.
            ELSEIF (levsto(i) < 0._r8) THEN
               invalid_restart = .true.
            ENDIF
            IF (invalid_restart) EXIT
         ENDDO
      ENDIF
#ifdef USEMPI
      CALL mpi_allreduce (MPI_IN_PLACE, invalid_restart, 1, MPI_LOGICAL, MPI_LOR, p_comm_glb, p_err)
#endif
      IF (invalid_restart) THEN
         IF (p_is_master) write(*,'(A)') &
            'ERROR read_levee_restart: levsto contains a negative or non-finite value.'
         CALL CoLM_stop()
      ENDIF

      IF (has_restart_var(2) == 1) THEN
         IF (.not. visible_volume_preloaded) THEN
            IF (present(volwater_ucat_io)) THEN
               CALL vector_read_and_scatter (file_restart, volwater_ucat_io, numucat, 'volwater_ucat', ucat_data_address)
            ENDIF
         ENDIF
         IF (present(volwater_ucat_valid_io)) volwater_ucat_valid_io = .true.
      ENDIF

      do_fold = .false.
      IF (present(fold_protected_to_visible)) do_fold = fold_protected_to_visible
      ! Fold protected storage whenever the current configuration no longer
      ! has a levee at that cell (global levee-off restart or per-cell levee
      ! removal); silently zeroing levsto here would violate the restart water
      ! budget. Same-mode restarts do not support arbitrary levee geometry edits
      ! (levee_hgt/levee_frc changes or adding levees on wet cells); incompatible
      ! (V, P) inventories are rejected in levee_restore_dual_pool.
      folded_volume = 0._r8
      n_folded_cells = 0
      fold_failed = .false.
      legacy_fold_failed = .false.
      reservoir_fold_failed = .false.
      IF (has_restart_var(1) == 1 .and. p_is_worker .and. allocated(has_levee)) THEN
         visible_volume_ready = has_restart_var(2) == 1
         IF (.not. visible_volume_ready .and. present(wdsrf_ucat_in)) THEN
            IF (allocated(wdsrf_ucat_in) .and. present(volwater_ucat_io)) THEN
               DO i = 1, min(numucat, size(wdsrf_ucat_in), size(volwater_ucat_io))
                  IF (has_levee(i)) THEN
                     volwater_ucat_io(i) = levee_visible_volume_from_stage(i, wdsrf_ucat_in(i), levsto(i))
                  ELSE
                     volwater_ucat_io(i) = floodplain_curve(i)%volume(wdsrf_ucat_in(i))
                  ENDIF
               ENDDO
               visible_volume_ready = .true.
            ENDIF
         ENDIF

         DO i = 1, min(numucat, size(has_levee), size(levsto))
            fold_this_cell = do_fold .or. (.not. has_levee(i))
            IF (.not. fold_this_cell) CYCLE

            IF (levsto(i) > 0._r8) THEN
               ! Without persisted visible volume, the old levee-side stage
               ! does not uniquely determine river-side storage after the
               ! levee mask changes. Reconstructing it with the current
               ! no-levee curve and then adding levsto can double-count water.
               IF (has_restart_var(2) == 0) THEN
                  legacy_fold_failed = .true.
                  CYCLE
               ENDIF
               ! A current reservoir cell stores its visible water in volresv,
               ! not volwater_ucat. The old levee pool cannot be mapped
               ! unambiguously here because reservoir construction timing may
               ! also have changed, so fail instead of silently losing mass.
               IF (allocated(lake_type)) THEN
                  IF (i <= size(lake_type)) THEN
                     IF (lake_type(i) == 2) THEN
                        reservoir_fold_failed = .true.
                        CYCLE
                     ENDIF
                  ENDIF
               ENDIF
               IF (present(volwater_ucat_io) .and. visible_volume_ready) THEN
                  IF (i <= size(volwater_ucat_io)) THEN
                     volwater_ucat_io(i) = volwater_ucat_io(i) + levsto(i)
                     IF (present(storage_folded_out)) storage_folded_out(i) = .true.
                     folded_volume = folded_volume + levsto(i)
                     n_folded_cells = n_folded_cells + 1
                     levsto(i) = 0._r8
                  ELSE
                     fold_failed = .true.
                  ENDIF
               ELSE
                  fold_failed = .true.
               ENDIF
            ELSE
               levsto(i) = 0._r8
            ENDIF
            IF (levsto(i) == 0._r8 .and. allocated(levdph)) levdph(i) = 0._r8
         ENDDO
      ENDIF

#ifdef USEMPI
      CALL mpi_allreduce (MPI_IN_PLACE, folded_volume, 1, MPI_REAL8, MPI_SUM, p_comm_glb, p_err)
      CALL mpi_allreduce (MPI_IN_PLACE, n_folded_cells, 1, MPI_INTEGER, MPI_SUM, p_comm_glb, p_err)
      CALL mpi_allreduce (MPI_IN_PLACE, fold_failed, 1, MPI_LOGICAL, MPI_LOR, p_comm_glb, p_err)
      CALL mpi_allreduce (MPI_IN_PLACE, legacy_fold_failed, 1, MPI_LOGICAL, MPI_LOR, p_comm_glb, p_err)
      CALL mpi_allreduce (MPI_IN_PLACE, reservoir_fold_failed, 1, MPI_LOGICAL, MPI_LOR, p_comm_glb, p_err)
#endif
      IF (legacy_fold_failed) THEN
         IF (p_is_master) THEN
            write(*,'(A)') 'ERROR read_levee_restart: protected storage must be folded, but the restart lacks volwater_ucat.'
            write(*,'(A)') '      The old levee-side stage cannot reconstruct visible storage without double counting.'
         ENDIF
         CALL CoLM_stop()
      ENDIF
      IF (reservoir_fold_failed) THEN
         IF (p_is_master) THEN
            write(*,'(A)') 'ERROR read_levee_restart: protected storage exists on a current reservoir cell; '
            write(*,'(A)') '      levee-to-reservoir restart mapping is ambiguous. Use a compatible restart configuration.'
         ENDIF
         CALL CoLM_stop()
      ENDIF
      IF (fold_failed) THEN
         IF (p_is_master) THEN
            write(*,'(A)') 'ERROR read_levee_restart: cannot fold protected storage without a valid visible volume.'
         ENDIF
         CALL CoLM_stop()
      ENDIF
      IF (present(volwater_ucat_valid_io)) THEN
         IF (has_restart_var(2) == 1 .or. n_folded_cells > 0) volwater_ucat_valid_io = .true.
      ENDIF
      IF (p_is_master .and. n_folded_cells > 0) THEN
         write(*,'(A,ES12.4,A,I0,A)') 'WARNING read_levee_restart: folded ', &
            folded_volume, ' m^3 protected storage from ', n_folded_cells, &
            ' currently non-leveed cell(s) into visible routing storage.'
      ENDIF

   END SUBROUTINE read_levee_restart


   ! =========================================================================
   SUBROUTINE levee_final ()
   ! =========================================================================

   IMPLICIT NONE

      IF (allocated(has_levee    )) deallocate(has_levee    )
      IF (allocated(levee_frc    )) deallocate(levee_frc    )
      IF (allocated(levee_hgt    )) deallocate(levee_hgt    )
      IF (allocated(levee_dst    )) deallocate(levee_dst    )
      IF (allocated(levee_bashgt )) deallocate(levee_bashgt )
      IF (allocated(levee_bassto )) deallocate(levee_bassto )
      IF (allocated(levee_topsto )) deallocate(levee_topsto )
      IF (allocated(levee_filsto      )) deallocate(levee_filsto      )
      IF (allocated(levee_unprot_area )) deallocate(levee_unprot_area )
      IF (allocated(levee_prot_h0     )) deallocate(levee_prot_h0     )
      IF (allocated(levee_prot_ilev   )) deallocate(levee_prot_ilev   )
      IF (allocated(levsto            )) deallocate(levsto            )
      IF (allocated(levdph        )) deallocate(levdph        )

   END SUBROUTINE levee_final

END MODULE MOD_Grid_RiverLakeLevee
#endif
