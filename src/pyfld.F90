MODULE pyfld
   !!======================================================================
   !!                       ***  MODULE pyfld  ***
   !! Python module :   variables defined in core memory
   !!======================================================================
   !! History :  4.2  ! 2025-11  (A. Barge)  Original code
   !!----------------------------------------------------------------------

   !!----------------------------------------------------------------------
   !!   pyfld_alloc : allocation of fields arrays for Python coupling module (pycpl)
   !!----------------------------------------------------------------------
   !!=====================================================
   USE oce            ! ocean fields
   USE dom_oce        ! ocean metrics fields
   USE par_oce        ! ocean parameters
   USE lib_mpp        ! MPP library
   USE pycpl          ! Python coupling module
   USE iom

   IMPLICIT NONE
   PUBLIC

   !!----------------------------------------------------------------------
   !!                    2D Python coupling Module fields
   !!----------------------------------------------------------------------
   ! REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:)  :: fld_2D    !: dummy field to store 2D fields

   !!----------------------------------------------------------------------
   !!                    3D Python coupling Module fields
   !!----------------------------------------------------------------------
   ! REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:)  :: fld_3D  !: dummy field to store 3D fields

CONTAINS

   SUBROUTINE init_python_fields()
      !!----------------------------------------------------------------------
      !!             ***  ROUTINE init_python_fields  ***
      !!
      !! ** Purpose :   Initialisation of the Python module
      !!
      !! ** Method  :   * Allocate arrays for Python fields
      !!                * Configure Python coupling
      !!----------------------------------------------------------------------
      !
      ! Allocate fields
      ! ALLOCATE( fld_2D(jpi,jpj) , fld_3D(jpi,jpj,jpk) )
      !
      ! configure coupling
      CALL init_python_coupling()
      !
   END SUBROUTINE init_python_fields


   SUBROUTINE finalize_python_fields()
      !!----------------------------------------------------------------------
      !!             ***  ROUTINE finalize_python_fields  ***
      !!
      !! ** Purpose :   Free memory used by Python module
      !!
      !! ** Method  :   * deallocate arrays for Python fields
      !!                * deallocate Python coupling
      !!----------------------------------------------------------------------
      !
      ! Free memory
      ! DEALLOCATE( fld_2D, fld_3D )
      !
      ! terminate coupling environment
      CALL finalize_python_coupling()
      !
   END SUBROUTINE finalize_python_fields

   SUBROUTINE send_something_to_python(kt, temperature, salinity)
      INTEGER, INTENT(IN) :: kt
      REAL(wp), INTENT(IN) :: temperature(:,:,:), salinity(:,:,:)
      !!----------------------------------------------------------------------
      !!             ***  ROUTINE send_something_to_python  ***
      !!
      !! ** Purpose :   Demonstration of sending 3D fields to Python module
      !!
      !! ** Method  :   * Send temperature and salinity fields to Python module
      !!                  via eophis API
      !!----------------------------------------------------------------------
      !
      CALL send_to_python('temperature', temperature, kt)
      CALL send_to_python('salinity', salinity, kt)
      !
   END SUBROUTINE send_something_to_python

END MODULE pyfld
