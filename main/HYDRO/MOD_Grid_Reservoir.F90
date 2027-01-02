#include <define.h>

#ifdef GridRiverLakeFlow
MODULE MOD_Grid_Reservoir
!-----------------------------------------------------------------------
! DESCRIPTION:
!
!    Reservoir module in gridded mesh.
!
! Created by Shupeng Zhang, Oct 2025
!-----------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_DataType

   integer :: totalnumresv = 0
   integer :: numresv = 0
   integer,  allocatable :: ucat2resv   (:)
   integer,  allocatable :: resv_global_id(:)
   integer,  allocatable :: resv_ucid     (:)
   type(pointer_int32_1d), allocatable :: resv_data_address (:)


   ! parameters
   integer,  allocatable :: dam_GRAND_ID  (:)  ! GRAND dam ID

   integer,  allocatable :: dam_build_year(:)  ! year in which the dam/barrier was built

   real(r8), allocatable :: volresv_total (:)  ! total reservoir volume      [m^3]
   real(r8), allocatable :: volresv_emerg (:)  ! emergency reservoir volume  [m^3]
   real(r8), allocatable :: volresv_adjust(:)  ! adjustment reservoir volume [m^3]
   real(r8), allocatable :: volresv_normal(:)  ! normal reservoir volume     [m^3]

   ! H22 static parameters, only allocated for method 2.
   real(r8), allocatable :: volresv_flood (:)  ! flood-control onset C [m^3]
   real(r8), allocatable :: resv_h22_coeff(:)  ! inflow release coefficient k [-]

   real(r8), allocatable :: qresv_flood   (:)  ! flood reservoir outflow      [m^3/s]
   real(r8), allocatable :: qresv_adjust  (:)  ! adjustment reservoir outflow [m^3/s]
   real(r8), allocatable :: qresv_normal  (:)  ! normal reservoir outflow     [m^3/s]

   ! fluxes
   real(r8), allocatable :: qresv_in      (:)  ! reservoir inflow  [m^3/s]
   real(r8), allocatable :: qresv_out     (:)  ! reservoir outflow [m^3/s]

   ! -- PUBLIC SUBROUTINEs --
   PUBLIC :: reservoir_init
   PUBLIC :: reservoir_operation
   PUBLIC :: reservoir_final
   PRIVATE :: nf90_check_resv, read_resv_int_var, read_resv_real_var, funato_thresholds

CONTAINS

   ! -------
   SUBROUTINE reservoir_init ( )

   USE MOD_SPMD_Task
   USE MOD_NetCDFSerial
   USE MOD_Utils
   USE MOD_Namelist,              only: DEF_ReservoirPara_file, DEF_Reservoir_Method, &
      DEF_UnitCatchment_regional, regional_unitcatchment_file
   USE MOD_Grid_RiverLakeNetwork, only: numucat, ucat_ucid, lake_type
   USE, INTRINSIC :: ieee_arithmetic, only: ieee_is_finite

   IMPLICIT NONE

   ! Local variables
   character(len=256) :: parafile

   integer,  allocatable :: dam_seq(:), order(:), loc2all(:), ordinal_count(:)
   integer,  allocatable :: catalogue_to_active(:), gid_sorted(:), gid_order(:)
   real(r8), allocatable :: rcache (:)
   integer,  allocatable :: icache (:)
   logical,  allocatable :: miss_gid(:), miss_seq(:), miss_year(:), miss_tot(:), miss_con(:)
   logical,  allocatable :: miss_qn(:), miss_qf(:), miss_fld(:), miss_upreal(:)
   logical,  allocatable :: miss_year_loc(:), miss_tot_loc(:), miss_con_loc(:)
   logical,  allocatable :: miss_qn_loc(:), miss_qf_loc(:)
   logical :: has_fldvol_var

   integer :: i, j, iloc, irsv, idx, nresv, iworker, nresv_catalogue, ndropped, ninvalid_seq
   integer,  allocatable :: src_index(:), regional_index(:)
   real(r8) :: flood_capacity, upstream_area


      parafile = DEF_ReservoirPara_file

      ! 1 = Funato et al.; 2 = Hanazaki et al. as implemented in CaMa-Flood PR #124.
      IF (DEF_Reservoir_Method /= 1 .and. DEF_Reservoir_Method /= 2) &
         CALL CoLM_stop ('unsupported reservoir operation method')

      CALL read_resv_int_var (parafile, 'dam_GRAND_ID', dam_GRAND_ID, miss_gid)
      CALL read_resv_int_var (parafile, 'dam_seq',      dam_seq,      miss_seq)

      nresv_catalogue = size(dam_seq)
      IF (size(dam_GRAND_ID) /= nresv_catalogue) &
         CALL CoLM_stop ('reservoir dam_GRAND_ID and dam_seq lengths differ')

      ! Ignore catalogue rows with masked or non-positive dam_seq before regional
      ! remapping and sorting so a positive _FillValue/missing_value cannot match
      ! an active unit catchment ID.
      ninvalid_seq = 0
      DO i = 1, nresv_catalogue
         IF (miss_seq(i) .or. dam_seq(i) <= 0) THEN
            dam_seq(i) = -i
            ninvalid_seq = ninvalid_seq + 1
         ENDIF
      ENDDO
      IF (p_is_master .and. ninvalid_seq > 0) write(*,'(A,I0,A)') &
         'Warning: ', ninvalid_seq, ' reservoir catalogue rows have missing or non-positive dam_seq and are ignored'

      IF (DEF_UnitCatchment_regional) THEN
         IF (p_is_master) THEN
            IF (ncio_var_exist(parafile, 'seq_src_index', readflag = .false.)) &
               CALL CoLM_stop ('DEF_ReservoirPara_file must use the source unit catchment numbering')
         ENDIF
         CALL ncio_read_bcast_serial (regional_unitcatchment_file (), 'seq_src_index', src_index)
         IF (size(src_index) > 0) THEN
            allocate (regional_index (max(maxval(src_index), 1)))
         ELSE
            allocate (regional_index (1))
         ENDIF
         regional_index = 0
         DO i = 1, size(src_index)
            IF (src_index(i) >= 1) regional_index(src_index(i)) = i
         ENDDO
         DO i = 1, nresv_catalogue
            IF (dam_seq(i) >= 1) THEN
               iloc = 0
               IF (dam_seq(i) <= size(regional_index)) iloc = regional_index(dam_seq(i))
               IF (iloc > 0) THEN
                  dam_seq(i) = iloc
               ELSE
                  dam_seq(i) = -i
               ENDIF
            ENDIF
         ENDDO
         deallocate (src_index, regional_index)
      ENDIF

      numresv = 0

      allocate (order (nresv_catalogue))
      order = (/(i, i = 1, nresv_catalogue)/)

      IF (nresv_catalogue > 1) CALL quicksort (nresv_catalogue, dam_seq, order)

      ndropped = 0

      ! One reservoir per unit catchment: when several rows share a dam_seq, keep the
      ! first row in the file and drop the others (their seq becomes -row, never matched).
      IF (nresv_catalogue > 1) THEN
         IF (any(dam_seq(2:nresv_catalogue) == dam_seq(1:nresv_catalogue-1))) THEN
            allocate (icache (nresv_catalogue))
            icache(order) = dam_seq
            i = 1
            DO WHILE (i < nresv_catalogue)
               iloc = i
               DO WHILE (iloc < nresv_catalogue)
                  IF (dam_seq(iloc+1) /= dam_seq(i)) EXIT
                  iloc = iloc + 1
               ENDDO
               IF (iloc > i) THEN
                  irsv = minval(order(i:iloc))
                  IF (p_is_master) write(*,'(A,I0,A,I0,A)') 'Warning: ', iloc-i+1, &
                     ' dams share unit catchment ', dam_seq(i), ', only the first in the file is kept:'
                  DO j = i, iloc
                     IF (p_is_master) write(*,'(A,I0,A)') '   GRAND_ID ', dam_GRAND_ID(order(j)), &
                        trim(merge(' (kept)   ', ' (dropped)', order(j) == irsv))
                     IF (order(j) /= irsv) THEN
                        icache(order(j)) = -order(j)
                        ndropped = ndropped + 1
                     ENDIF
                  ENDDO
               ENDIF
               i = iloc + 1
            ENDDO
            dam_seq = icache
            order   = (/(i, i = 1, nresv_catalogue)/)
            CALL quicksort (nresv_catalogue, dam_seq, order)
            deallocate (icache)
         ENDIF
      ENDIF

      IF (p_is_worker) THEN

         allocate (ucat2resv (numucat))
         allocate (loc2all   (numucat))
         ucat2resv = 0

         numresv = 0
         DO i = 1, numucat
            iloc = find_in_sorted_list1 (ucat_ucid(i), nresv_catalogue, dam_seq)
            IF (iloc > 0) THEN
               numresv = numresv + 1
               lake_type(i) = 2
               ucat2resv(i) = numresv
               loc2all  (numresv) = order(iloc)
            ENDIF
         ENDDO

         allocate (resv_ucid     (numresv))
         IF (numresv > 0) THEN
            DO i = 1, numucat
               IF (ucat2resv(i) > 0) resv_ucid(ucat2resv(i)) = ucat_ucid(i)
            ENDDO
         ENDIF

      ENDIF

      allocate (ordinal_count(nresv_catalogue))
      ordinal_count = 0
      IF (p_is_worker) THEN
         DO irsv = 1, numresv
            IF (loc2all(irsv) < 1 .or. loc2all(irsv) > nresv_catalogue) &
               CALL CoLM_stop ('invalid reservoir parameter-table ordinal')
            ordinal_count(loc2all(irsv)) = ordinal_count(loc2all(irsv)) + 1
         ENDDO
      ENDIF
#ifdef USEMPI
      IF (nresv_catalogue > 0) CALL mpi_allreduce (MPI_IN_PLACE, ordinal_count, nresv_catalogue, &
         MPI_INTEGER, MPI_SUM, p_comm_glb, p_err)
#endif
      IF (nresv_catalogue > 0) THEN
         IF (any(ordinal_count > 1)) THEN
            IF (p_is_master) write(*,'(A,I0)') &
               'ERROR: reservoir rows mapped to multiple active ucatch owners=', count(ordinal_count > 1)
            CALL CoLM_stop ('active reservoir ucatch IDs must map one-to-one to parameter rows')
         ENDIF
         IF (p_is_master .and. count(ordinal_count == 0) > ndropped + ninvalid_seq) write(*,'(A,I0,A,I0)') &
            'Reservoir catalogue rows outside active domain: ', &
            count(ordinal_count == 0) - ndropped - ninvalid_seq, ' of ', nresv_catalogue
         DO i = 1, nresv_catalogue
            IF (ordinal_count(i) > 0) THEN
               IF (miss_gid(i) .or. dam_GRAND_ID(i) <= 0) THEN
                  IF (p_is_master) write(*,'(A,I0,A,I0)') &
                     'ERROR: invalid or missing active dam_GRAND_ID at row ', i, ': ', dam_GRAND_ID(i)
                  CALL CoLM_stop ('invalid or missing active reservoir dam_GRAND_ID')
               ENDIF
            ENDIF
         ENDDO
      ENDIF

      allocate (catalogue_to_active(nresv_catalogue))
      catalogue_to_active = 0
      totalnumresv = 0
      DO i = 1, nresv_catalogue
         IF (ordinal_count(i) > 0) THEN
            totalnumresv = totalnumresv + 1
            catalogue_to_active(i) = totalnumresv
         ENDIF
      ENDDO
      dam_GRAND_ID = pack(dam_GRAND_ID, ordinal_count > 0)
      IF (totalnumresv > 1) THEN
         allocate (gid_sorted(totalnumresv), gid_order(totalnumresv))
         gid_sorted = dam_GRAND_ID
         gid_order  = (/(i, i = 1, totalnumresv)/)
         CALL quicksort (totalnumresv, gid_sorted, gid_order)
         IF (any(gid_sorted(2:totalnumresv) == gid_sorted(1:totalnumresv-1))) THEN
            IF (p_is_master) write(*,'(A,I0)') 'ERROR: duplicate active reservoir dam_GRAND_ID count=', &
               count(gid_sorted(2:totalnumresv) == gid_sorted(1:totalnumresv-1))
            CALL CoLM_stop ('duplicate active reservoir dam_GRAND_ID')
         ENDIF
         deallocate (gid_sorted, gid_order)
      ENDIF
      IF (p_is_worker) THEN
         allocate (resv_global_id(numresv))
         IF (numresv > 0) resv_global_id = catalogue_to_active(loc2all(1:numresv))
      ENDIF
      deallocate (ordinal_count)
      deallocate (catalogue_to_active)

#ifdef USEMPI
      IF (p_is_master) THEN

         allocate (resv_data_address (0:p_np_worker-1))

         DO iworker = 0, p_np_worker-1

            CALL mpi_recv (nresv, 1, MPI_INTEGER, &
               p_address_worker(iworker), mpi_tag_mesg, p_comm_glb, p_stat, p_err)

            IF (nresv > 0) THEN
               allocate (resv_data_address(iworker)%val (nresv))
               CALL mpi_recv (resv_data_address(iworker)%val, nresv, MPI_INTEGER, &
                  p_address_worker(iworker), mpi_tag_data, p_comm_glb, p_stat, p_err)
            ENDIF
         ENDDO

      ELSEIF (p_is_worker) THEN

         CALL mpi_send (numresv, 1, MPI_INTEGER, p_address_master, mpi_tag_mesg, p_comm_glb, p_err)

         IF (numresv > 0) THEN
            CALL mpi_send (resv_global_id, numresv, MPI_INTEGER, p_address_master, &
               mpi_tag_data, p_comm_glb, p_err)
         ENDIF

      ENDIF

      IF (.not. p_is_master .and. .not. allocated(resv_data_address)) THEN
         allocate (resv_data_address (0:-1))
      ENDIF
#else
      IF (numresv > 0) THEN
         allocate (resv_data_address (0:0))
         allocate (resv_data_address(0)%val (numresv))
         resv_data_address(0)%val = resv_global_id
      ENDIF
#endif

      IF (p_is_worker) THEN

         IF (numresv > 0) THEN

            allocate (dam_build_year (numresv))

            allocate (volresv_total  (numresv))
            allocate (volresv_emerg  (numresv))
            allocate (volresv_adjust (numresv))
            allocate (volresv_normal (numresv))
            IF (DEF_Reservoir_Method == 2) THEN
               allocate (volresv_flood (numresv), resv_h22_coeff (numresv))
            ENDIF

            allocate (qresv_flood    (numresv))
            allocate (qresv_adjust   (numresv))
            allocate (qresv_normal   (numresv))

            allocate (qresv_in       (numresv))
            allocate (qresv_out      (numresv))

            allocate (miss_year_loc  (numresv))
            allocate (miss_tot_loc   (numresv))
            allocate (miss_con_loc   (numresv))
            allocate (miss_qn_loc    (numresv))
            allocate (miss_qf_loc    (numresv))

         ENDIF

      ENDIF

      CALL read_resv_int_var (parafile, 'dam_year', icache, miss_year)
      IF (size(icache) /= nresv_catalogue) &
         CALL CoLM_stop ('reservoir dam_year and dam_seq lengths differ')
      IF (p_is_worker .and. (numresv > 0)) THEN
         dam_build_year = icache(loc2all(1:numresv))
         miss_year_loc  = miss_year(loc2all(1:numresv))
      ENDIF

      CALL read_resv_real_var (parafile, 'dam_TotalVol_mcm', rcache, miss_tot)
      IF (size(rcache) /= nresv_catalogue) &
         CALL CoLM_stop ('reservoir dam_TotalVol_mcm and dam_seq lengths differ')
      IF (p_is_worker .and. (numresv > 0)) THEN
         miss_tot_loc = miss_tot(loc2all(1:numresv))
         DO irsv = 1, numresv
            idx = loc2all(irsv)
            IF (miss_tot_loc(irsv) .or. .not. ieee_is_finite(rcache(idx)) .or. &
                abs(rcache(idx)) > huge(1._r8) * 1.e-7_r8) THEN
               miss_tot_loc(irsv) = .true.
               volresv_total(irsv) = 0._r8
            ELSE
               volresv_total(irsv) = rcache(idx) * 1.e6_r8
            ENDIF
         ENDDO
      ENDIF

      CALL read_resv_real_var (parafile, 'dam_ConVol_mcm', rcache, miss_con)
      IF (size(rcache) /= nresv_catalogue) &
         CALL CoLM_stop ('reservoir dam_ConVol_mcm and dam_seq lengths differ')
      IF (p_is_worker .and. (numresv > 0)) THEN
         miss_con_loc = miss_con(loc2all(1:numresv))
         DO irsv = 1, numresv
            idx = loc2all(irsv)
            IF (miss_con_loc(irsv) .or. .not. ieee_is_finite(rcache(idx)) .or. &
                abs(rcache(idx)) > huge(1._r8) * 1.e-7_r8) THEN
               miss_con_loc(irsv) = .true.
               volresv_normal(irsv) = 0._r8
            ELSE
               volresv_normal(irsv) = rcache(idx) * 1.e6_r8
            ENDIF
         ENDDO
      ENDIF

      CALL read_resv_real_var (parafile, 'dam_Qn', rcache, miss_qn)
      IF (size(rcache) /= nresv_catalogue) &
         CALL CoLM_stop ('reservoir dam_Qn and dam_seq lengths differ')
      IF (p_is_worker .and. (numresv > 0)) THEN
         qresv_normal = rcache(loc2all(1:numresv))
         miss_qn_loc  = miss_qn(loc2all(1:numresv))
      ENDIF

      CALL read_resv_real_var (parafile, 'dam_Qf', rcache, miss_qf)
      IF (size(rcache) /= nresv_catalogue) &
         CALL CoLM_stop ('reservoir dam_Qf and dam_seq lengths differ')
      IF (p_is_worker .and. (numresv > 0)) THEN
         qresv_flood = rcache(loc2all(1:numresv))
         miss_qf_loc = miss_qf(loc2all(1:numresv))
      ENDIF

      has_fldvol_var = .false.
      IF (DEF_Reservoir_Method == 1 .and. totalnumresv > 0) THEN
         IF (p_is_master) has_fldvol_var = ncio_var_exist(parafile, 'dam_FldVol_mcm', readflag = .false.)
#ifdef USEMPI
         CALL mpi_bcast (has_fldvol_var, 1, MPI_LOGICAL, p_address_master, p_comm_glb, p_err)
#endif
         IF (has_fldvol_var) THEN
            CALL read_resv_real_var (parafile, 'dam_FldVol_mcm', rcache, miss_fld)
            IF (size(rcache) /= nresv_catalogue) CALL CoLM_stop ('dam_FldVol_mcm length differs from dam_seq')
         ELSE
            IF (p_is_master) write(*,'(A)') &
               'INFO reservoir_init: dam_FldVol_mcm absent; using TotalVol - ConVol as flood capacity.'
         ENDIF
      ENDIF

      ! Read collectively using the original catalogue order, including on empty workers.
      ! A globally inactive catalogue does not require H22-specific parameters.
      IF (DEF_Reservoir_Method == 2 .and. totalnumresv > 0) THEN
         CALL read_resv_real_var (parafile, 'dam_upreal', rcache, miss_upreal)
         IF (size(rcache) /= nresv_catalogue) &
            CALL CoLM_stop ('reservoir dam_upreal and dam_seq lengths differ')
      ENDIF

      IF (p_is_worker) THEN
         DO irsv = 1, numresv
            idx = loc2all(irsv)
            ! Preserve GRanD dam_year == -99 (unknown existing dam, always built) unless masked.
            IF (miss_year_loc(irsv) .or. &
                (dam_build_year(irsv) <= 0 .and. dam_build_year(irsv) /= -99)) THEN
               write(*,'(A,I0,A,I0,A,L1)') 'Invalid active dam_year row=', idx, &
                  ' value=', dam_build_year(irsv), ' masked=', miss_year_loc(irsv)
               CALL CoLM_stop ('invalid or missing active reservoir dam_year')
            ENDIF
            IF (miss_tot_loc(irsv) .or. miss_con_loc(irsv) .or. &
                miss_qn_loc(irsv)  .or. miss_qf_loc(irsv)) THEN
               write(*,'(A,I0,A,4L1)') 'Missing/fill active parameter row=', idx, &
                  ' tot/con/qn/qf=', miss_tot_loc(irsv), miss_con_loc(irsv), &
                  miss_qn_loc(irsv), miss_qf_loc(irsv)
               CALL CoLM_stop ('missing or fill active reservoir volume or outflow parameter')
            ENDIF
            IF (.not. ieee_is_finite(volresv_total(irsv)) .or. volresv_total(irsv) <= 0._r8 .or. &
                .not. ieee_is_finite(volresv_normal(irsv)) .or. volresv_normal(irsv) <= 0._r8 .or. &
                volresv_normal(irsv) > volresv_total(irsv) .or. &
                .not. ieee_is_finite(qresv_normal(irsv)) .or. qresv_normal(irsv) < 0._r8 .or. &
                .not. ieee_is_finite(qresv_flood(irsv)) .or. qresv_flood(irsv) < 0._r8 .or. &
                qresv_flood(irsv) < qresv_normal(irsv)) THEN
               write(*,*) 'Invalid active parameter row=', idx, ' GRAND_ID=', &
                  dam_GRAND_ID(resv_global_id(irsv)), ' tot/con/qn/qf=', &
                  volresv_total(irsv), volresv_normal(irsv), qresv_normal(irsv), qresv_flood(irsv)
               IF (DEF_Reservoir_Method == 2) THEN
                  CALL CoLM_stop ('invalid active H22 reservoir storage, discharge or dam_upreal')
               ELSE
                  CALL CoLM_stop ('invalid active reservoir volume or outflow parameter')
               ENDIF
            ENDIF
            IF (DEF_Reservoir_Method == 1) THEN
               IF (has_fldvol_var) THEN
                  IF (miss_fld(idx) .or. .not. ieee_is_finite(rcache(idx)) .or. &
                      abs(rcache(idx)) > huge(1._r8) * 1.e-7_r8) THEN
                     write(*,'(A,I0,A,L1)') 'Invalid or missing M1 dam_FldVol_mcm row=', idx, &
                        ' masked=', miss_fld(idx)
                     CALL CoLM_stop ('invalid Funato reservoir capacities or thresholds')
                  ENDIF
                  flood_capacity = rcache(idx) * 1.e6_r8
               ELSE
                  flood_capacity = volresv_total(irsv) - volresv_normal(irsv)
               ENDIF
               IF (.not. funato_thresholds(volresv_total(irsv), volresv_normal(irsv), flood_capacity, &
                                           volresv_adjust(irsv), volresv_emerg(irsv))) THEN
                  write(*,*) 'Invalid M1 row, total/conservation/flood (m3)', idx, &
                     volresv_total(irsv), volresv_normal(irsv), flood_capacity
                  CALL CoLM_stop ('invalid Funato reservoir capacities or thresholds')
               ENDIF
               qresv_adjust  (irsv) = (qresv_normal(irsv) + qresv_flood(irsv)) * 0.5_r8
            ELSE
               upstream_area = rcache(idx)  ! km^2
               IF (miss_upreal(idx) .or. .not. ieee_is_finite(upstream_area) .or. &
                   upstream_area <= 0._r8 .or. (upstream_area * 0.2_r8) <= 0._r8) &
                  CALL CoLM_stop ('invalid active H22 reservoir storage, discharge or dam_upreal')
               volresv_flood(irsv) = volresv_normal(irsv)
               flood_capacity = volresv_total(irsv) - volresv_flood(irsv)
               volresv_normal(irsv) = 0.5_r8 * volresv_flood(irsv)
               ! Match the legacy LDAMH22 branch of CaMa-Flood PR #124: 0.95, not 0.8.
               volresv_emerg(irsv) = volresv_flood(irsv) + 0.95_r8 * flood_capacity
               resv_h22_coeff(irsv) = max(1._r8 - flood_capacity * 1.e-6_r8 / (upstream_area * 0.2_r8), 0._r8)
               IF (.not. (volresv_normal(irsv) < volresv_flood(irsv) .and. &
                          volresv_flood(irsv) <= volresv_emerg(irsv) .and. &
                          volresv_emerg(irsv) <= volresv_total(irsv) .and. &
                          ieee_is_finite(resv_h22_coeff(irsv)))) &
                  CALL CoLM_stop ('invalid active H22 reservoir storage, discharge or dam_upreal')
               ! Adjustment parameters are unused by H22.
               volresv_adjust(irsv) = 0._r8
               qresv_adjust(irsv) = 0._r8
            ENDIF
         ENDDO
      ENDIF

      IF (allocated(dam_seq      )) deallocate(dam_seq      )
      IF (allocated(order        )) deallocate(order        )
      IF (allocated(loc2all      )) deallocate(loc2all      )
      IF (allocated(rcache       )) deallocate(rcache       )
      IF (allocated(icache       )) deallocate(icache       )
      IF (allocated(miss_gid     )) deallocate(miss_gid     )
      IF (allocated(miss_seq     )) deallocate(miss_seq     )
      IF (allocated(miss_year    )) deallocate(miss_year    )
      IF (allocated(miss_tot     )) deallocate(miss_tot     )
      IF (allocated(miss_con     )) deallocate(miss_con     )
      IF (allocated(miss_qn      )) deallocate(miss_qn      )
      IF (allocated(miss_qf      )) deallocate(miss_qf      )
      IF (allocated(miss_fld     )) deallocate(miss_fld     )
      IF (allocated(miss_upreal  )) deallocate(miss_upreal  )
      IF (allocated(miss_year_loc)) deallocate(miss_year_loc)
      IF (allocated(miss_tot_loc )) deallocate(miss_tot_loc )
      IF (allocated(miss_con_loc )) deallocate(miss_con_loc )
      IF (allocated(miss_qn_loc  )) deallocate(miss_qn_loc  )
      IF (allocated(miss_qf_loc  )) deallocate(miss_qf_loc  )

   END SUBROUTINE reservoir_init


   ! -------
   SUBROUTINE nf90_check_resv (status, context)
      USE netcdf, only: NF90_NOERR, nf90_strerror
      USE MOD_SPMD_Task, only: CoLM_stop
      IMPLICIT NONE
      integer,          intent(in) :: status
      character(len=*), intent(in) :: context
      IF (status /= NF90_NOERR) THEN
         CALL CoLM_stop ('Netcdf error: '//trim(context)//': '//trim(nf90_strerror(status)))
      ENDIF
   END SUBROUTINE nf90_check_resv


   ! -------
   ! Read a 1D integer reservoir catalogue variable together with explicit
   ! _FillValue / missing_value metadata (falling back to NetCDF default fill
   ! value for the variable's stored integer type when _FillValue is absent).
   SUBROUTINE read_resv_int_var (filename, varname, vals, is_missing)
      USE netcdf
      USE MOD_SPMD_Task
      IMPLICIT NONE
      character(len=*),     intent(in)  :: filename, varname
      integer, allocatable, intent(out) :: vals (:)
      logical, allocatable, intent(out) :: is_missing (:)

      integer :: ncid, varid, xtype, ndims, dimids(NF90_MAX_VAR_DIMS)
      integer :: vlen, att_xtype, natt, status, k, a
      integer, allocatable :: missing_flag(:), att_vals(:)
      logical :: fexist

      vlen = 0
      IF (p_is_master) THEN
         inquire (file=trim(filename), exist=fexist)
         IF (.not. fexist) CALL CoLM_stop ('Netcdf error: file not found: '//trim(filename))
         CALL nf90_check_resv (nf90_open(trim(filename), NF90_NOWRITE, ncid), 'open '//trim(filename))
         CALL nf90_check_resv (nf90_inq_varid(ncid, trim(varname), varid), 'variable '//trim(varname)//' not found')
         CALL nf90_check_resv (nf90_inquire_variable(ncid, varid, xtype=xtype, ndims=ndims, dimids=dimids), &
            'inquire '//trim(varname))
         IF (ndims /= 1) CALL CoLM_stop ('Netcdf error: reservoir variable '//trim(varname)//' must be 1D')
         IF (xtype /= NF90_BYTE .and. xtype /= NF90_SHORT .and. xtype /= NF90_INT) &
            CALL CoLM_stop ('Netcdf error: reservoir integer variable '//trim(varname)//' has unsupported type')
         CALL nf90_check_resv (nf90_inquire_dimension(ncid, dimids(1), len=vlen), 'inquire dim '//trim(varname))
         allocate (vals(vlen), missing_flag(vlen))
         missing_flag = 0
         IF (vlen > 0) THEN
            CALL nf90_check_resv (nf90_get_var(ncid, varid, vals), 'read '//trim(varname))
            status = nf90_inquire_attribute(ncid, varid, '_FillValue', xtype=att_xtype, len=natt)
            IF (status == NF90_NOERR) THEN
               IF (att_xtype /= NF90_BYTE .and. att_xtype /= NF90_SHORT .and. att_xtype /= NF90_INT) &
                  CALL CoLM_stop ('Netcdf error: non-integer _FillValue on '//trim(varname))
               IF (natt > 0) THEN
                  allocate (att_vals(natt))
                  CALL nf90_check_resv (nf90_get_att(ncid, varid, '_FillValue', att_vals), &
                     'read _FillValue '//trim(varname))
                  DO a = 1, natt
                     DO k = 1, vlen
                        IF (vals(k) == att_vals(a)) missing_flag(k) = 1
                     ENDDO
                  ENDDO
                  deallocate (att_vals)
               ENDIF
            ELSEIF (status == NF90_ENOTATT) THEN
               SELECT CASE (xtype)
               CASE (NF90_INT)
                  WHERE (vals == nf90_fill_int) missing_flag = 1
               CASE (NF90_SHORT)
                  WHERE (vals == int(nf90_fill_short)) missing_flag = 1
               CASE (NF90_BYTE)
                  WHERE (vals == int(nf90_fill_byte)) missing_flag = 1
               END SELECT
            ELSE
               CALL nf90_check_resv (status, 'inquire _FillValue '//trim(varname))
            ENDIF

            status = nf90_inquire_attribute(ncid, varid, 'missing_value', xtype=att_xtype, len=natt)
            IF (status == NF90_NOERR) THEN
               IF (att_xtype /= NF90_BYTE .and. att_xtype /= NF90_SHORT .and. att_xtype /= NF90_INT) &
                  CALL CoLM_stop ('Netcdf error: non-integer missing_value on '//trim(varname))
               IF (natt > 0) THEN
                  allocate (att_vals(natt))
                  CALL nf90_check_resv (nf90_get_att(ncid, varid, 'missing_value', att_vals), &
                     'read missing_value '//trim(varname))
                  DO a = 1, natt
                     DO k = 1, vlen
                        IF (vals(k) == att_vals(a)) missing_flag(k) = 1
                     ENDDO
                  ENDDO
                  deallocate (att_vals)
               ENDIF
            ELSEIF (status /= NF90_ENOTATT) THEN
               CALL nf90_check_resv (status, 'inquire missing_value '//trim(varname))
            ENDIF
         ENDIF
         CALL nf90_check_resv (nf90_close(ncid), 'close '//trim(filename))
      ENDIF

#ifdef USEMPI
      CALL mpi_bcast (vlen, 1, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
      IF (.not. p_is_master) allocate (vals(vlen), missing_flag(vlen))
      IF (vlen > 0) THEN
         CALL mpi_bcast (vals,         vlen, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
         CALL mpi_bcast (missing_flag, vlen, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
      ENDIF
#endif

      allocate (is_missing(vlen))
      IF (vlen > 0) THEN
         is_missing = (missing_flag /= 0)
      ENDIF
      deallocate (missing_flag)

   END SUBROUTINE read_resv_int_var


   ! -------
   ! Read a 1D real(r8) reservoir catalogue variable together with explicit
   ! _FillValue / missing_value metadata (falling back to NetCDF default fill
   ! value for the variable's stored numeric type when _FillValue is absent) and
   ! flag all non-finite (NaN / Inf) entries.
   SUBROUTINE read_resv_real_var (filename, varname, vals, is_missing)
      USE netcdf
      USE MOD_SPMD_Task
      USE, INTRINSIC :: ieee_arithmetic, only: ieee_is_finite
      IMPLICIT NONE
      character(len=*),      intent(in)  :: filename, varname
      real(r8), allocatable, intent(out) :: vals (:)
      logical,  allocatable, intent(out) :: is_missing (:)

      integer :: ncid, varid, xtype, ndims, dimids(NF90_MAX_VAR_DIMS)
      integer :: vlen, att_xtype, natt, status, k, a
      integer,  allocatable :: missing_flag(:)
      real(r8), allocatable :: att_vals(:)
      logical :: fexist

      vlen = 0
      IF (p_is_master) THEN
         inquire (file=trim(filename), exist=fexist)
         IF (.not. fexist) CALL CoLM_stop ('Netcdf error: file not found: '//trim(filename))
         CALL nf90_check_resv (nf90_open(trim(filename), NF90_NOWRITE, ncid), 'open '//trim(filename))
         CALL nf90_check_resv (nf90_inq_varid(ncid, trim(varname), varid), 'variable '//trim(varname)//' not found')
         CALL nf90_check_resv (nf90_inquire_variable(ncid, varid, xtype=xtype, ndims=ndims, dimids=dimids), &
            'inquire '//trim(varname))
         IF (ndims /= 1) CALL CoLM_stop ('Netcdf error: reservoir variable '//trim(varname)//' must be 1D')
         IF (xtype /= NF90_BYTE .and. xtype /= NF90_SHORT .and. xtype /= NF90_INT .and. &
             xtype /= NF90_FLOAT .and. xtype /= NF90_DOUBLE) &
            CALL CoLM_stop ('Netcdf error: reservoir numeric variable '//trim(varname)//' has unsupported type')
         CALL nf90_check_resv (nf90_inquire_dimension(ncid, dimids(1), len=vlen), 'inquire dim '//trim(varname))
         allocate (vals(vlen), missing_flag(vlen))
         missing_flag = 0
         IF (vlen > 0) THEN
            CALL nf90_check_resv (nf90_get_var(ncid, varid, vals), 'read '//trim(varname))
            status = nf90_inquire_attribute(ncid, varid, '_FillValue', xtype=att_xtype, len=natt)
            IF (status == NF90_NOERR) THEN
               IF (att_xtype /= NF90_BYTE .and. att_xtype /= NF90_SHORT .and. att_xtype /= NF90_INT .and. &
                   att_xtype /= NF90_FLOAT .and. att_xtype /= NF90_DOUBLE) &
                  CALL CoLM_stop ('Netcdf error: non-numeric _FillValue on '//trim(varname))
               IF (natt > 0) THEN
                  allocate (att_vals(natt))
                  CALL nf90_check_resv (nf90_get_att(ncid, varid, '_FillValue', att_vals), &
                     'read _FillValue '//trim(varname))
                  DO a = 1, natt
                     IF (.not. ieee_is_finite(att_vals(a))) CYCLE
                     DO k = 1, vlen
                        IF (ieee_is_finite(vals(k)) .and. vals(k) == att_vals(a)) missing_flag(k) = 1
                     ENDDO
                  ENDDO
                  deallocate (att_vals)
               ENDIF
            ELSEIF (status == NF90_ENOTATT) THEN
               SELECT CASE (xtype)
               CASE (NF90_DOUBLE)
                  DO k = 1, vlen
                     IF (ieee_is_finite(vals(k)) .and. vals(k) == nf90_fill_double) missing_flag(k) = 1
                  ENDDO
               CASE (NF90_FLOAT)
                  DO k = 1, vlen
                     IF (ieee_is_finite(vals(k)) .and. vals(k) == real(nf90_fill_float, r8)) missing_flag(k) = 1
                  ENDDO
               CASE (NF90_INT)
                  DO k = 1, vlen
                     IF (ieee_is_finite(vals(k)) .and. vals(k) == real(nf90_fill_int, r8)) missing_flag(k) = 1
                  ENDDO
               CASE (NF90_SHORT)
                  DO k = 1, vlen
                     IF (ieee_is_finite(vals(k)) .and. vals(k) == real(nf90_fill_short, r8)) missing_flag(k) = 1
                  ENDDO
               CASE (NF90_BYTE)
                  DO k = 1, vlen
                     IF (ieee_is_finite(vals(k)) .and. vals(k) == real(nf90_fill_byte, r8)) missing_flag(k) = 1
                  ENDDO
               END SELECT
            ELSE
               CALL nf90_check_resv (status, 'inquire _FillValue '//trim(varname))
            ENDIF

            status = nf90_inquire_attribute(ncid, varid, 'missing_value', xtype=att_xtype, len=natt)
            IF (status == NF90_NOERR) THEN
               IF (att_xtype /= NF90_BYTE .and. att_xtype /= NF90_SHORT .and. att_xtype /= NF90_INT .and. &
                   att_xtype /= NF90_FLOAT .and. att_xtype /= NF90_DOUBLE) &
                  CALL CoLM_stop ('Netcdf error: non-numeric missing_value on '//trim(varname))
               IF (natt > 0) THEN
                  allocate (att_vals(natt))
                  CALL nf90_check_resv (nf90_get_att(ncid, varid, 'missing_value', att_vals), &
                     'read missing_value '//trim(varname))
                  DO a = 1, natt
                     IF (.not. ieee_is_finite(att_vals(a))) CYCLE
                     DO k = 1, vlen
                        IF (ieee_is_finite(vals(k)) .and. vals(k) == att_vals(a)) missing_flag(k) = 1
                     ENDDO
                  ENDDO
                  deallocate (att_vals)
               ENDIF
            ELSEIF (status /= NF90_ENOTATT) THEN
               CALL nf90_check_resv (status, 'inquire missing_value '//trim(varname))
            ENDIF

            DO k = 1, vlen
               IF (.not. ieee_is_finite(vals(k))) missing_flag(k) = 1
            ENDDO
         ENDIF
         CALL nf90_check_resv (nf90_close(ncid), 'close '//trim(filename))
      ENDIF

#ifdef USEMPI
      CALL mpi_bcast (vlen, 1, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
      IF (.not. p_is_master) allocate (vals(vlen), missing_flag(vlen))
      IF (vlen > 0) THEN
         CALL mpi_bcast (vals,         vlen, MPI_REAL8,   p_address_master, p_comm_glb, p_err)
         CALL mpi_bcast (missing_flag, vlen, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
      ENDIF
#endif

      allocate (is_missing(vlen))
      IF (vlen > 0) THEN
         is_missing = (missing_flag /= 0)
      ENDIF
      deallocate (missing_flag)

   END SUBROUTINE read_resv_real_var


   ! M1 only. Inputs and outputs in m3. Allow float32/MCM conversion roundoff.
   logical FUNCTION funato_thresholds(total, normal, flood, adjust, emerg) RESULT(ok)
      USE, INTRINSIC :: ieee_arithmetic, only: ieee_is_finite
      USE netcdf, only: nf90_fill_double
      implicit none
      real(r8), intent(in) :: total, normal, flood
      real(r8), intent(out) :: adjust, emerg
      real(r8) :: tol
      ok = .false.
      IF (.not. all(ieee_is_finite([total, normal, flood]))) RETURN
      IF (any([total, normal, flood] == nf90_fill_double * 1.e6_r8)) RETURN
      IF (normal <= 0._r8 .or. total < normal .or. flood < 0._r8 .or. flood > total) RETURN
      tol = max(1.e-5_r8, 8._r8 * epsilon(total)) * total
      IF (abs((total - normal) - flood) > tol) RETURN
      IF (flood == 0._r8) THEN
         adjust = normal
         emerg  = normal
         ok = (normal <= total)
      ELSE
         adjust = normal + 0.10_r8 * flood
         emerg  = normal + 0.95_r8 * flood
         ! Tiny positive flood pools below floating-point resolution collapse
         ! safely to a zero-width flood pool instead of causing division by zero.
         IF (adjust <= normal .or. emerg <= adjust) THEN
            adjust = normal
            emerg  = normal
            ok = (emerg <= total)
         ELSE
            ok = (normal < adjust .and. adjust < emerg .and. emerg <= total)
         ENDIF
      ENDIF
   END FUNCTION funato_thresholds


   SUBROUTINE reservoir_operation (method, irsv, qin, vol, qout)

   USE MOD_SPMD_Task, only: CoLM_stop
   USE, INTRINSIC :: ieee_arithmetic, only: ieee_is_finite
   IMPLICIT NONE
   integer,  intent(in)  :: method
   integer,  intent(in)  :: irsv
   real(r8), intent(in)  :: qin, vol
   real(r8), intent(out) :: qout

   ! local variables
   real(r8) :: q1

      IF (.not. ieee_is_finite(vol) .or. .not. ieee_is_finite(qin) .or. vol < 0._r8) THEN
         CALL CoLM_stop ('reservoir_operation: invalid non-finite or negative storage/inflow')
      ENDIF

      SELECT CASE (method)
      CASE (1)
         ! *** Reference ***
         ! [1] Mizuki Funato, Dai Yamazaki, Dung Trung Vu.
         ! Development of an Improved Reservoir Operation Scheme for Global Flood Modeling (CaMa-Flood v4.20).
         ! ESS Open Archive . October 24, 2024.

         IF (vol > volresv_emerg(irsv)) THEN
            qout = max(qin, qresv_flood(irsv))
         ELSEIF (vol > volresv_adjust(irsv) .and. volresv_emerg(irsv) > volresv_adjust(irsv)) THEN
            qout = qresv_adjust(irsv) + (qresv_flood(irsv)-qresv_adjust(irsv)) &
               * ((vol-volresv_adjust(irsv))/(volresv_emerg(irsv)-volresv_adjust(irsv)))**0.1
            IF (qin > qresv_flood(irsv) .and. volresv_emerg(irsv) > volresv_normal(irsv)) THEN
               q1 = qresv_normal(irsv) + (qin-qresv_normal(irsv)) &
                  * (vol-volresv_normal(irsv))/(volresv_emerg(irsv)-volresv_normal(irsv))
               qout = max(q1, qout)
            ENDIF
         ELSEIF (vol > volresv_normal(irsv) .and. volresv_adjust(irsv) > volresv_normal(irsv)) THEN
            qout = qresv_normal(irsv) + (qresv_adjust(irsv)-qresv_normal(irsv)) &
               * ((vol-volresv_normal(irsv))/(volresv_adjust(irsv)-volresv_normal(irsv)))**3.
         ELSEIF (volresv_normal(irsv) > 0._r8) THEN
            qout = (vol/volresv_normal(irsv))**0.5 * qresv_normal(irsv)
         ELSE
            qout = 0._r8
         ENDIF

      CASE (2)
         ! Hanazaki et al. (2022), legacy LDAMH22 in CaMa-Flood PR #124.
         ! Preserve its exact interval boundaries, including the high-inflow jump at C.
         IF (vol <= volresv_normal(irsv)) THEN
            qout = qresv_normal(irsv) * (vol / volresv_flood(irsv))
         ELSEIF (vol <= volresv_flood(irsv)) THEN
            IF (qin >= qresv_flood(irsv)) THEN
               qout = 0.5_r8 * qresv_normal(irsv) &
                  + (vol-volresv_normal(irsv)) / (volresv_flood(irsv)-volresv_normal(irsv)) &
                  * (qresv_flood(irsv)-qresv_normal(irsv))
            ELSE
               qout = 0.5_r8 * qresv_normal(irsv) &
                  + ((vol-volresv_normal(irsv)) / (volresv_emerg(irsv)-volresv_normal(irsv)))**2 &
                  * (qresv_flood(irsv)-qresv_normal(irsv))
            ENDIF
         ELSEIF (vol < volresv_emerg(irsv)) THEN
            IF (qin >= qresv_flood(irsv)) THEN
               qout = qresv_flood(irsv) + resv_h22_coeff(irsv) &
                  * (vol-volresv_flood(irsv)) / (volresv_emerg(irsv)-volresv_flood(irsv)) &
                  * (qin-qresv_flood(irsv))
            ELSE
               qout = 0.5_r8 * qresv_normal(irsv) &
                  + ((vol-volresv_normal(irsv)) / (volresv_emerg(irsv)-volresv_normal(irsv)))**2 &
                  * (qresv_flood(irsv)-qresv_normal(irsv))
            ENDIF
         ELSE
            qout = max(qin, qresv_flood(irsv))
         ENDIF

      CASE DEFAULT
         CALL CoLM_stop ('unsupported reservoir operation method')
      END SELECT

   END SUBROUTINE reservoir_operation


   SUBROUTINE reservoir_final ()

   IMPLICIT NONE

      IF (allocated(ucat2resv        )) deallocate (ucat2resv        )
      IF (allocated(resv_global_id   )) deallocate (resv_global_id   )
      IF (allocated(resv_ucid        )) deallocate (resv_ucid        )
      IF (allocated(resv_data_address)) deallocate (resv_data_address)

      IF (allocated(dam_GRAND_ID     )) deallocate (dam_GRAND_ID     )
      IF (allocated(dam_build_year   )) deallocate (dam_build_year   )

      IF (allocated(volresv_total    )) deallocate (volresv_total    )
      IF (allocated(volresv_emerg    )) deallocate (volresv_emerg    )
      IF (allocated(volresv_adjust   )) deallocate (volresv_adjust   )
      IF (allocated(volresv_normal   )) deallocate (volresv_normal   )
      IF (allocated(volresv_flood    )) deallocate (volresv_flood    )
      IF (allocated(resv_h22_coeff   )) deallocate (resv_h22_coeff   )

      IF (allocated(qresv_flood      )) deallocate (qresv_flood      )
      IF (allocated(qresv_adjust     )) deallocate (qresv_adjust     )
      IF (allocated(qresv_normal     )) deallocate (qresv_normal     )

      IF (allocated(qresv_in         )) deallocate (qresv_in         )
      IF (allocated(qresv_out        )) deallocate (qresv_out        )

   END SUBROUTINE reservoir_final

END MODULE MOD_Grid_Reservoir
#endif
