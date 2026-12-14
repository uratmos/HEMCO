!------------------------------------------------------------------------------
!                   Harmonized Emissions Component (HEMCO)                    !
!------------------------------------------------------------------------------
!BOP
!
! !MODULE: hcox_gc_14co_mod.F90
!
! !DESCRIPTION: HEMCO extension for cosmogenic and secondary 14CO.
!  Routes each source to total 14CO and source
!  tracers using the HEMCO emissions category.
!
!  References:
!  Poluianov, S. V., G. A. Kovaltsov, A. L. Mishev, and I. G. Usoskin
!    (2016), Production of cosmogenic isotopes 7Be, 10Be, 14C, 22Na,
!    and 36Cl in the atmosphere: Altitudinal profiles of yield functions,
!    J. Geophys. Res. Atmos., 121, 8125-8136, doi:10.1002/2016JD025034.
!  Mak, J. E., C. A. M. Brenninkmeijer, and J. Tamaresis (1994),
!    Atmospheric 14CO observations and their use for estimating carbon
!    monoxide removal rates, J. Geophys. Res. Atmos., 99, 22915-22922,
!    doi:10.1029/94JD01931.
!  Smart, D. F., and M. A. Shea (2005), A review of geomagnetic cutoff
!    rigidities for earth-orbiting spacecraft, Adv. Space Res., 36,
!    2012-2020, doi:10.1016/j.asr.2004.09.015.
!
! !INTERFACE:
!
MODULE HCOX_GC_14CO_Mod
!
! !USES:
!
  USE HCO_Error_Mod
  USE HCO_State_Mod,  ONLY : HCO_State   ! Derived type for HEMCO state
  USE HCOX_State_Mod, ONLY : Ext_State   ! Derived type for External state

  IMPLICIT NONE
  PRIVATE
!
! !PUBLIC MEMBER FUNCTIONS:
!
  PUBLIC  :: HcoX_GC_14CO_Run
  PUBLIC  :: HcoX_GC_14CO_Init
  PUBLIC  :: HcoX_GC_14CO_Final
!
  ! Cached evaluations are valid for a single file revision and time slice.
  TYPE :: CachedField
     INTEGER :: Key(3) = 0
     REAL(hp), ALLOCATABLE :: XY(:,:), XYZ(:,:,:)
  END TYPE CachedField

  INTERFACE Eval_Cached
     MODULE PROCEDURE Eval_Cached_2D, Eval_Cached_3D
  END INTERFACE Eval_Cached

  TYPE :: MyInst

   ! Emissions indices etc.
   INTEGER               :: Instance
   INTEGER               :: ExtNr         ! Main Extension number
   INTEGER, ALLOCATABLE :: SpeciesID(:), SpeciesCategory(:)
   REAL(hp), ALLOCATABLE :: Production(:,:,:)
   REAL(hp), ALLOCATABLE :: Phi(:), Rigidity(:), Depth(:)
   INTEGER :: SmpAxis = 0, GcrAxis = 0, DepthAxis = 0
   LOGICAL :: DepthAscending = .FALSE.
   INTEGER, ALLOCATABLE :: SmpIndex(:,:), GcrIndex(:,:)
   REAL(hp), ALLOCATABLE :: PreviousSmp(:,:), PreviousGcr(:,:)
   TYPE(CachedField) :: CosmicFields(2), FireFields(8), BvocFields(12), MethaneFields(5)
   REAL(hp), ALLOCATABLE :: FireBase(:,:)
   INTEGER :: FireBaseKeys(3,6) = 0, FireBaseMonth = 0
   INTEGER :: FireRatioMonth = 0
   REAL(hp) :: FireFuelRatio(4)
   CHARACTER(LEN=255) :: GcrField = ''
   LOGICAL :: HistoricalSmp = .TRUE.
   REAL(hp) :: ConstantSmp = 0.0_hp
   LOGICAL :: Cosmogenic = .TRUE., OnlineBVOC = .FALSE., OnlineCH4 = .FALSE.
   CHARACTER(LEN=64), ALLOCATABLE :: FireByYear(:)
   LOGICAL :: FireDaily = .FALSE.
   REAL(hp) :: BiomassLifetime(4)
   REAL(hp), ALLOCATABLE :: FireRatio(:), FireIntegral(:)
   REAL(hp) :: NmvocCoYield
   TYPE(MyInst), POINTER :: NextInst => NULL()
  END TYPE MyInst

  TYPE(MyInst), POINTER :: AllInst => NULL()

  ! Categories reported in HEMCO_Diagn.rc for the GC_14CO extension.
  INTEGER, PARAMETER :: FireCategory = 1, NmvocCategory = 20, MethaneCategory = 21
  INTEGER, PARAMETER :: CosmicCategory = 90, CosmicLSCategory = 91
  INTEGER, PARAMETER :: FirstFireYear = 1750, LastFireYear = 2022
  CHARACTER(LEN=7), PARAMETER :: FireNames(3) = &
       [ CHARACTER(LEN=7) :: 'BB4CMIP', 'GFED4', 'GFAS' ]
  INTEGER, PARAMETER :: FireFirstYears(3) = [ 1750, 1997, 2003 ]
  INTEGER, PARAMETER :: FireLastYears(3) = [ 2015, 2022, 2022 ]
  INTEGER, PARAMETER :: FirstRatioYear = 1850
  INTEGER, PARAMETER :: FirstCosmoYear = 1850, LastCosmoYear = 2022
  REAL(hp), PARAMETER :: MWCO = (12.011_hp + 15.999_hp)*1e-3_hp
  REAL(hp), PARAMETER :: MW14CO = (14.0032420_hp + 15.999_hp)*1e-3_hp
  REAL(hp), PARAMETER :: XNUMOL_14CO = 6.022140857d23 / 29.9981566086d-3
  REAL(hp), PARAMETER :: r2d = 180d0 / 3.14159d0
  REAL(hp), PARAMETER :: d2r = 3.14159d0 / 180d0

!EOP
!------------------------------------------------------------------------------
!BOC
CONTAINS
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Eval_Cached_2D
!
! !DESCRIPTION: Reuses a 2D HEMCO evaluation while its file record is current.
!
! !INTERFACE:
!
  SUBROUTINE Eval_Cached_2D( HcoState, Name, Cache, Field, RC )
!
! !USES:
!
    USE HCO_Calc_Mod, ONLY : HCO_EvalFld
!
! !INPUT PARAMETERS:
!
    CHARACTER(LEN=*), INTENT(IN) :: Name             ! HEMCO field name
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    TYPE(CachedField), INTENT(INOUT) :: Cache         ! Evaluation and record key
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
! !OUTPUT PARAMETERS:
!
    REAL(hp), INTENT(OUT) :: Field(:,:)             ! Evaluated field
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: Key(3)

    Key = Field_Record_Key( HcoState, Name )
    IF ( ALL(Key == Cache%Key) .AND. Key(3) > 0 .AND. ALLOCATED(Cache%XY) ) THEN
       Field = Cache%XY
       RC = HCO_SUCCESS
       RETURN
    ENDIF
    CALL HCO_EvalFld( HcoState, Name, Field, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    Cache%Key = Key
    IF ( Key(3) > 0 ) Cache%XY = Field

  END SUBROUTINE Eval_Cached_2D
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Eval_Cached_3D
!
! !DESCRIPTION: Reuses a 3D HEMCO evaluation while its file record is current.
!
! !INTERFACE:
!
  SUBROUTINE Eval_Cached_3D( HcoState, Name, Cache, Field, RC )
!
! !USES:
!
    USE HCO_Calc_Mod, ONLY : HCO_EvalFld
!
! !INPUT PARAMETERS:
!
    CHARACTER(LEN=*), INTENT(IN) :: Name             ! HEMCO field name
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    TYPE(CachedField), INTENT(INOUT) :: Cache         ! Evaluation and record key
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
! !OUTPUT PARAMETERS:
!
    REAL(hp), INTENT(OUT) :: Field(:,:,:)             ! Evaluated field
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: Key(3)

    Key = Field_Record_Key( HcoState, Name )
    IF ( ALL(Key == Cache%Key) .AND. Key(3) > 0 .AND. ALLOCATED(Cache%XYZ) ) THEN
       Field = Cache%XYZ
       RC = HCO_SUCCESS
       RETURN
    ENDIF
    CALL HCO_EvalFld( HcoState, Name, Field, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    Cache%Key = Key
    IF ( Key(3) > 0 ) Cache%XYZ = Field

  END SUBROUTINE Eval_Cached_3D
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Field_Record_Key
!
! !DESCRIPTION: Identifies the selected record for a plain file-backed field.
!  Fields with independent scale factors, time varying vertical placement,
!  or local-time selection retain the full HEMCO evaluation path.
!
! !INTERFACE:
!
  FUNCTION Field_Record_Key( HcoState, Name ) RESULT(Key)
!
! !USES:
!
    USE HCO_DataCont_Mod, ONLY : ListCont_Find
    USE HCO_Tidx_Mod, ONLY : tIDx_GetIndx
    USE HCO_Types_Mod, ONLY : ListCont, FileData, HCO_EMISL_LEV
!
! !INPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    CHARACTER(LEN=*), INTENT(IN) :: Name             ! HEMCO field name
!
! !RETURN VALUE:
!
    INTEGER :: Key(3)                                ! Container, read revision, time slice
!
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(ListCont), POINTER :: Entry
    TYPE(FileData), POINTER :: Data
    LOGICAL :: Found

    Key = 0
    CALL ListCont_Find( HcoState%EmisList, Name, Found, Entry )
    IF ( .NOT. Found ) RETURN
    IF ( Entry%Dct%nScalID > 0 ) RETURN
    IF ( Entry%Dct%levScalID1 > 0 .OR. Entry%Dct%levScalID2 > 0 ) RETURN

    Data => Entry%Dct%Dta
    IF ( .NOT. Data%ncRead .OR. Data%ReadRevision == 0 ) RETURN
    IF ( .NOT. ASSOCIATED(Data%tIDx) ) RETURN
    IF ( .NOT. ASSOCIATED(Data%tIDx, HcoState%AlltIDx%CONSTANT) .AND. &
         .NOT. ASSOCIATED(Data%tIDx, HcoState%AlltIDx%HOURLY_GRID) ) RETURN

    IF ( Data%SpaceDim /= 3 ) THEN
       IF ( Data%EmisL1Unit /= HCO_EMISL_LEV .OR. Data%EmisL2Unit /= HCO_EMISL_LEV ) RETURN
       IF ( Data%EmisL1 /= 1.0_hp .OR. Data%EmisL2 /= 1.0_hp ) RETURN
    ENDIF
    Key = [ Entry%Dct%cID, Data%ReadRevision, tIDx_GetIndx(HcoState, Data, 1, 1) ]

  END FUNCTION Field_Record_Key
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: HCOX_GC_14CO_Run
!
! !DESCRIPTION: Assembles prescribed inventories and computes enabled online
!  sources for each 14CO tracer.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE HCOX_GC_14CO_Run( ExtState, HcoState, RC )
!
! !USES:
!
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(Ext_State), POINTER :: ExtState              ! Extension state
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst), POINTER :: Inst
    CHARACTER(LEN=*), PARAMETER :: Loc = 'HCOX_GC_14CO_Run'

    IF ( ExtState%GC_14CO <= 0 ) RETURN
    CALL HCO_ENTER( HcoState%Config%Err, Loc, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    CALL InstGet( ExtState%GC_14CO, Inst, RC )
    IF ( RC /= HCO_SUCCESS ) THEN
       CALL HCO_ERROR( 'Cannot find 14CO extension instance', RC, THISLOC=Loc )
       RETURN
    ENDIF

    IF ( ALLOCATED(Inst%FireByYear) ) THEN
       CALL Run_Biomass_Burning( Inst, HcoState, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
    ENDIF
    IF ( Inst%OnlineBVOC ) THEN
       CALL Run_NMVOC_Oxidation( Inst, HcoState, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
    ENDIF
    IF ( Inst%OnlineCH4 ) THEN
       CALL Run_Methane_Oxidation( Inst, HcoState, ExtState%TK%Arr%Val, ExtState%AIR%Arr%Val, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
    ENDIF
    IF ( Inst%Cosmogenic ) THEN
       CALL Run_Cosmogenic_Production( Inst, ExtState, HcoState, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
    ENDIF

    CALL HCO_LEAVE( HcoState%Config%Err, RC )

  END SUBROUTINE HCOX_GC_14CO_Run
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Run_Cosmogenic_Production
!
! !DESCRIPTION: Computes 14CO production from atmospheric column mass, solar
!  modulation potential, geomagnetic cutoff rigidity, and the production
!  lookup table.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Run_Cosmogenic_Production( Inst, ExtState, HcoState, RC )
!
! !USES:
!
    USE HCO_Clock_Mod, ONLY : HcoClock_Get
    USE, INTRINSIC :: IEEE_Arithmetic, ONLY : IEEE_Is_Finite
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst                  ! Extension instance
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(Ext_State), POINTER :: ExtState              ! Supplies the local tropopause level
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: I, J, L, Year, Index(3)
    CHARACTER(LEN=255) :: SmpField, Message
    CHARACTER(LEN=*), PARAMETER :: Loc = 'Run_Cosmogenic_Production'
    REAL(hp) :: P_TMP, C14_TMP, Depth
    REAL(hp) :: Smp(HcoState%Nx,HcoState%Ny), Gcr(HcoState%Nx,HcoState%Ny)
    REAL(hp), TARGET :: Flux(HcoState%Nx,HcoState%Ny,HcoState%Nz)

    CALL HcoClock_Get( HcoState%Clock, cYYYY=Year, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( Year < FirstCosmoYear .OR. Year > LastCosmoYear ) THEN
       CALL HCO_ERROR( 'Cosmogenic reconstruction year must be within 1850-2022', RC, THISLOC=Loc )
       RETURN
    ENDIF

    ! A fixed potential applies uniformly across the grid and in time.
    Smp = Inst%ConstantSmp
    IF ( Inst%HistoricalSmp ) THEN
       IF ( Year <= 1950 ) THEN
          SmpField = 'C14_SMP_Owens2024'
       ELSE
          SmpField = 'C14_SMP_Vaisanen2026'
       ENDIF
       CALL Eval_Cached( HcoState, SmpField, Inst%CosmicFields(1), Smp, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
       IF ( ANY(.NOT. IEEE_Is_Finite(Smp)) .OR. ANY(Smp <= 0.0_hp) ) THEN
          WRITE(Message,'(A,I4,2A)') 'SMP data missing or invalid for ', Year, ': ', TRIM(SmpField)
          CALL HCO_ERROR( TRIM(Message), RC, THISLOC=Loc )
          RETURN
       ENDIF
    ENDIF

    CALL Eval_Cached( HcoState, Inst%GcrField, Inst%CosmicFields(2), Gcr, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( ANY(.NOT. IEEE_Is_Finite(Gcr)) .OR. ANY(Gcr < 0.0_hp) .OR. ALL(Gcr == 0.0_hp) ) THEN
       CALL HCO_ERROR( 'GCR data missing or invalid for '//TRIM(Inst%GcrField), RC, THISLOC=Loc )
       RETURN
    ENDIF

    ! Solar modulation and rigidity are invariant with height. Reuse the
    ! horizontal indices until the evaluated fields change.
    IF ( .NOT. ALLOCATED(Inst%SmpIndex) ) THEN
       ALLOCATE( Inst%SmpIndex(HcoState%Nx,HcoState%Ny), Inst%GcrIndex(HcoState%Nx,HcoState%Ny) )
       ALLOCATE( Inst%PreviousSmp(HcoState%Nx,HcoState%Ny), Inst%PreviousGcr(HcoState%Nx,HcoState%Ny) )
       Inst%PreviousSmp = HUGE(0.0_hp)
       Inst%PreviousGcr = HUGE(0.0_hp)
       Inst%SmpIndex = 0
       Inst%GcrIndex = 0
    ENDIF
    IF ( Inst%SmpIndex(1,1) == 0 .OR. ANY(Smp /= Inst%PreviousSmp) .OR. ANY(Gcr /= Inst%PreviousGcr) ) THEN
       DO J = 1, HcoState%Ny
       DO I = 1, HcoState%Nx
          Inst%SmpIndex(I,J) = MINLOC( ABS(Inst%Phi-Smp(I,J)), 1 )
          Inst%GcrIndex(I,J) = MINLOC( ABS(Inst%Rigidity-Gcr(I,J)), 1 )
       ENDDO
       ENDDO
       Inst%PreviousSmp = Smp
       Inst%PreviousGcr = Gcr
    ENDIF

    !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED) PRIVATE(I,J,L,P_TMP,C14_TMP,Depth,Index) SCHEDULE(STATIC)
    DO L = 1, HcoState%Nz
    DO J = 1, HcoState%Ny
    DO I = 1, HcoState%Nx
           ! Determine midpoint pressure [Pa]
           P_TMP = ( HcoState%Grid%PEDGE%Val(I,J,L) + &
                     HcoState%Grid%PEDGE%Val(I,J,L+1)    ) / 2.0_hp

           ! Determine atmospheric depth from TOA in [g cm-2]
           DEPTH = 1d-1 * ( P_TMP / HcoState%Phys%g0 )

           ! Get 14CO production from Poluianov et al., 2016 [atoms/g/s]
           ! Assuming 93% yield of 14C + O2 -> 14CO [Mak et al., 1994]
           Index(Inst%SmpAxis) = Inst%SmpIndex(I,J)
           Index(Inst%GcrAxis) = Inst%GcrIndex(I,J)
           Index(Inst%DepthAxis) = Nearest_Depth(Inst, Depth)
           C14_TMP = 0.93 * Inst%Production(Index(1),Index(2),Index(3))

           ! Calculate mass in layer
           P_TMP = ( HcoState%Grid%PEDGE%Val(I,J,L) - &
                     HcoState%Grid%PEDGE%Val(I,J,L+1) ) / HcoState%Phys%g0 ! kg/m2
           P_TMP = P_TMP * HcoState%Grid%AREA_M2%Val(I,J) * 1e3            ! kg/m2 -> g

           ! Convert production to atoms/s
           C14_TMP = C14_TMP * P_TMP

           ! ADD_C14 = [atoms/s] / [atom/kg] / [m2] = 14CO emissions [kg/m2/s]
           Flux(I,J,L) = ( C14_TMP / XNUMOL_14CO  ) / HcoState%Grid%AREA_M2%Val(I,J)

    ENDDO
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

    CALL Emit_To_Tracers( Inst, HcoState, Flux, CosmicCategory, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    ! A second copy goes only to the stratospheric source tracer.
    ! TropLev is the highest tropospheric level, so retain layers above it.
    IF ( ANY(Inst%SpeciesCategory == CosmicLSCategory) ) THEN
       DO L = 1, HcoState%Nz
          WHERE ( L <= ExtState%TropLev%Arr%Val )
             Flux(:,:,L) = 0.0_hp
          END WHERE
       ENDDO
       CALL Emit_To_Tracers( Inst, HcoState, Flux, CosmicLSCategory, RC )
    ENDIF
  END SUBROUTINE Run_Cosmogenic_Production
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Run_Biomass_Burning
!
! !DESCRIPTION: Converts monthly sector CO or daily bulk GFAS CO to surface
!  14CO using the historical isotope ratio integrated over each fuel lifetime.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Run_Biomass_Burning( Inst, HcoState, RC )
!
! !USES:
!
    USE HCO_Clock_Mod, ONLY : HcoClock_Get
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst                  ! Extension instance
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: Year, Month, Sector, DateMonth, Keys(3,6)
    REAL(hp) :: Time, Factor
    LOGICAL :: ReuseBase
    REAL(hp) :: CO(HcoState%Nx,HcoState%Ny)
    REAL(hp) :: Flux(HcoState%Nx,HcoState%Ny,HcoState%Nz)
    CHARACTER(LEN=4), PARAMETER :: Sectors(6) = &
         [ 'SAVA', 'BORF', 'TEMF', 'DEFO', 'PEAT', 'AGRI' ]
    INTEGER, PARAMETER :: FuelClass(6) = [ 1, 2, 2, 2, 3, 1 ]
    REAL(hp), PARAMETER :: COFactor(6) = &
         [ 0.063_hp, 0.127_hp, 0.088_hp, 0.093_hp, 0.210_hp, 0.102_hp ]
    CHARACTER(LEN=20) :: Prefix, Field
    CHARACTER(LEN=7) :: Inventory

    CALL HcoClock_Get( HcoState%Clock, cYYYY=Year, cMM=Month, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    IF ( Year < FirstFireYear .OR. Year > LastFireYear ) THEN
       CALL HCO_ERROR( 'Year outside the 14CO fire inventory coverage', RC, THISLOC='Run_Biomass_Burning' )
       RETURN
    ENDIF
    Inventory = Inst%FireByYear(Year)
    IF ( Inventory == '' ) THEN
       CALL HCO_ERROR( 'Simulation year missing from Fire inventory schedule', RC, THISLOC='Run_Biomass_Burning' )
       RETURN
    ENDIF
    ! Index relative to the January 1850 monthly midpoint.
    DateMonth = Year*100 + Month
    IF ( Inst%FireRatioMonth /= DateMonth ) THEN
       Time = REAL(12*(Year-FirstRatioYear) + Month-1, hp)
       DO Sector = 1, SIZE(Inst%FireFuelRatio)
          Inst%FireFuelRatio(Sector) = Biomass_Ratio( Inst, Time, Inst%BiomassLifetime(Sector) )
       ENDDO
       Inst%FireRatioMonth = DateMonth
    ENDIF

    Flux = 0.0_hp
    IF ( Inventory == 'GFAS' ) THEN
       Field = 'C14_GFAS_CO'
       CALL Eval_Cached( HcoState, Field, Inst%FireFields(7), CO, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
       Flux(:,:,1) = CO*Inst%FireFuelRatio(4)
    ELSE
       SELECT CASE ( Inventory )
       CASE ( 'BB4CMIP' )
          Prefix = 'C14_BB4CMIP_CO_'
       CASE ( 'GFED4' )
          Prefix = 'C14_GFED_DM_'
          IF ( Year < 2010 ) Prefix = 'C14_GFED_EARLY_'
       END SELECT
       ! Cache the sector sum only while all inventory records and the fuel
       ! isotope month agree. Apply the timing factors to a fresh copy below.
       DO Sector = 1, SIZE(Sectors)
          Keys(:,Sector) = Field_Record_Key( HcoState, TRIM(Prefix)//Sectors(Sector) )
       ENDDO
       ReuseBase = ALLOCATED(Inst%FireBase) .AND. Inst%FireBaseMonth == DateMonth .AND. &
                   ALL(Keys(3,:) > 0) .AND. ALL(Keys == Inst%FireBaseKeys)
       IF ( ReuseBase ) THEN
          Flux(:,:,1) = Inst%FireBase
       ELSE
          DO Sector = 1, SIZE(Sectors)
             CALL Eval_Cached( HcoState, TRIM(Prefix)//Sectors(Sector), Inst%FireFields(Sector), CO, RC )
             IF ( RC /= HCO_SUCCESS ) RETURN
             Factor = 1.0_hp
             IF ( Inventory == 'GFED4' ) Factor = COFactor(Sector)
             Flux(:,:,1) = Flux(:,:,1) + CO*Factor*Inst%FireFuelRatio(FuelClass(Sector))
          ENDDO
          IF ( ALL(Keys(3,:) > 0) ) THEN
             Inst%FireBase = Flux(:,:,1)
             Inst%FireBaseKeys = Keys
             Inst%FireBaseMonth = DateMonth
          ENDIF
       ENDIF
    ENDIF
    ! GFED4 activity fields are unitless multipliers on the monthly flux.
    ! Apply the daily factors when available.
    IF ( Inventory == 'GFED4' ) THEN
       IF ( Inst%FireDaily .AND. Year >= 2003 ) THEN
          Field = 'C14_GFED_FRAC_DAY'
          IF ( Year < 2010 ) Field = 'C14_GFED_EARLY_DAY'
          CALL Eval_Cached( HcoState, Field, Inst%FireFields(8), CO, RC )
          IF ( RC /= HCO_SUCCESS ) RETURN
          Flux(:,:,1) = Flux(:,:,1)*CO
       ENDIF
    ENDIF
    ! One carbon atom per CO molecule. Convert ordinary CO mass to 14CO mass.
    Flux(:,:,1) = Flux(:,:,1)*MW14CO/MWCO
    CALL Emit_To_Tracers( Inst, HcoState, Flux, FireCategory, RC )

  END SUBROUTINE Run_Biomass_Burning
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Biomass_Ratio
!
! !DESCRIPTION: Returns the atmospheric carbon isotope ratio averaged over the
!  fuel lifetime in years. Zero lifetime uses the instantaneous monthly ratio.
!\\
!\\
! !INTERFACE:
!
  REAL(hp) FUNCTION Biomass_Ratio( Inst, Time, Lifetime ) RESULT(Ratio)
!
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst), INTENT(IN) :: Inst
    REAL(hp), INTENT(IN) :: Time, Lifetime
    REAL(hp) :: Width, Start
    INTEGER :: Last, Left
    REAL(hp) :: Fraction

    Last = SIZE(Inst%FireRatio)
    Width = 12.0_hp*Lifetime
    Start = Time-Width

    ! Use the endpoint ratio outside the historical record. Snap very
    ! short windows to the instantaneous value to avoid cancellation.
    IF ( Time <= 0.0_hp ) THEN
       Ratio = Inst%FireRatio(1)
    ELSE IF ( Start >= REAL(Last-1,hp) ) THEN
       Ratio = Inst%FireRatio(Last)
    ELSE IF ( Width < 1.0e-6_hp ) THEN
       Left = MIN(INT(Time)+1, Last-1)
       Fraction = MIN(Time-REAL(Left-1,hp), 1.0_hp)
       Ratio = (1.0_hp-Fraction)*Inst%FireRatio(Left) + Fraction*Inst%FireRatio(Left+1)
    ELSE
       Ratio = ( Ratio_Primitive(Inst,Time) - Ratio_Primitive(Inst,Start) )/Width
    ENDIF

  END FUNCTION Biomass_Ratio
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Ratio_Primitive
!
! !DESCRIPTION: Evaluates the integral of the piecewise-linear monthly carbon
!  isotope record. Time is in months relative to the first record.
!\\
!\\
! !INTERFACE:
!
  REAL(hp) FUNCTION Ratio_Primitive( Inst, Time ) RESULT(Integral)
!
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst), INTENT(IN) :: Inst
    REAL(hp), INTENT(IN) :: Time
    INTEGER :: Left, Last
    REAL(hp) :: Fraction

    Last = SIZE(Inst%FireRatio)
    IF ( Time <= 0.0_hp ) THEN
       Integral = Time*Inst%FireRatio(1)
    ELSE IF ( Time >= REAL(Last-1,hp) ) THEN
       Integral = Inst%FireIntegral(Last) + (Time-REAL(Last-1,hp))*Inst%FireRatio(Last)
    ELSE
       Left = INT(Time)+1
       Fraction = Time-REAL(Left-1,hp)
       Integral = Inst%FireIntegral(Left) + Fraction*( Inst%FireRatio(Left) + &
            0.5_hp*Fraction*(Inst%FireRatio(Left+1)-Inst%FireRatio(Left)) )
    ENDIF

  END FUNCTION Ratio_Primitive
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Run_NMVOC_Oxidation
!
! !DESCRIPTION: Converts MEGAN precursor fluxes to surface 14CO using the
!  carbon yield and historical atmospheric CO2 isotope ratio.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Run_NMVOC_Oxidation( Inst, HcoState, RC )
!
! !USES:
!
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst                  ! Extension instance
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: N
    REAL(hp) :: Field(HcoState%Nx,HcoState%Ny), Ratio(HcoState%Nx,HcoState%Ny)
    REAL(hp) :: Flux(HcoState%Nx,HcoState%Ny,HcoState%Nz)
    CHARACTER(LEN=4), PARAMETER :: BVOC(11) = &
         [ 'ISOP','ACET','PRPE','C2H4','ALD2','MOH ','EOH ','MTPA','LIMO','MTPO','SESQ' ]
    INTEGER, PARAMETER :: Carbon(11) = [ 5,3,3,2,2,1,2,10,10,10,15 ]
    REAL(hp), PARAMETER :: Mass(11) = 1e-3_hp * &
         [ 68.13_hp,58.09_hp,42.09_hp,28.05_hp,44.06_hp,32.05_hp, &
           46.08_hp,136.23_hp,136.23_hp,136.23_hp,204.36_hp ]

    ! Legacy 14.2.0 secondary/NMVOC/MEGAN/process.R:
    ! Convert MEGAN precursor mass flux to mol C/m2/s, apply the configured
    ! CO yield and the monthly atmospheric 14C/C ratio, then convert
    ! to kg 14CO/m2/s.
    Flux = 0.0_hp
    DO N = 1, SIZE(BVOC)
       CALL Eval_Cached( HcoState, 'C14_BVOC_' // TRIM(BVOC(N)), Inst%BvocFields(N), Field, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
       Flux(:,:,1) = Flux(:,:,1) + Field*Carbon(N)/Mass(N)
    ENDDO
    CALL Eval_Cached( HcoState, 'C14_BVOC_RATIO', Inst%BvocFields(12), Ratio, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    Flux(:,:,1) = Flux(:,:,1)*Inst%NmvocCoYield*Ratio*MW14CO
    CALL Emit_To_Tracers( Inst, HcoState, Flux, NmvocCategory, RC )

  END SUBROUTINE Run_NMVOC_Oxidation
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Run_Methane_Oxidation
!
! !DESCRIPTION: Computes the three-dimensional methane oxidation flux and
!  distributes it to eligible 14CO tracers.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Run_Methane_Oxidation( Inst, HcoState, Temperature, DryAirMass, RC )
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst                  ! Extension instance
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
!
! !INPUT PARAMETERS:
!
    REAL(hp), INTENT(IN) :: Temperature(:,:,:)        ! Model air temperature [K]
    REAL(hp), INTENT(IN) :: DryAirMass(:,:,:)         ! Model dry air mass [kg]
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    REAL(hp) :: Flux(HcoState%Nx,HcoState%Ny,HcoState%Nz)

    CALL Calc_Methane_Oxidation( Inst, HcoState, Temperature, DryAirMass, Flux, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL Emit_To_Tracers( Inst, HcoState, Flux, MethaneCategory, RC )

  END SUBROUTINE Run_Methane_Oxidation
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Calc_Methane_Oxidation
!
! !DESCRIPTION: Reconstructs the 14CH4 mole fraction and converts OH loss at
!  model temperature to a layer 14CO flux in kg/m2/s.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Calc_Methane_Oxidation( Inst, HcoState, Temperature, DryAirMass, Flux, RC )
!
! !USES:
!
    USE HCO_CLOCK_MOD, ONLY : HcoClock_Get
!
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst               ! Extension instance
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
!
! !INPUT PARAMETERS:
!
    REAL(hp), INTENT(IN) :: Temperature(:,:,:)        ! Model air temperature [K]
    REAL(hp), INTENT(IN) :: DryAirMass(:,:,:)         ! Model dry air mass [kg]
!
! !OUTPUT PARAMETERS:
!
    REAL(hp), INTENT(OUT) :: Flux(:,:,:)              ! Layer flux [kg/m2/s]
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: I, J, L, Year
    REAL(hp) :: Value, SurfaceScale
    REAL(hp) :: Surface(HcoState%Nx,HcoState%Ny), Ratio(HcoState%Nx,HcoState%Ny)
    REAL(hp) :: OH(HcoState%Nx,HcoState%Ny,HcoState%Nz)

    CALL HcoClock_Get( HcoState%Clock, cYYYY=Year, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    ! Select by simulation year. Convert NOAA ppbv to mol/mol, the units
    ! already used by the historical Meinshausen field.
    IF ( Year < 1982 ) THEN
       CALL Eval_Cached( HcoState, 'C14_SURFACE_CH4_MEINSHAUSEN', Inst%MethaneFields(1), Surface, RC )
       SurfaceScale = 1.0_hp
    ELSE
       CALL Eval_Cached( HcoState, 'C14_SURFACE_CH4_NOAA', Inst%MethaneFields(5), Surface, RC )
       SurfaceScale = 1e-9_hp
    ENDIF
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL Eval_Cached( HcoState, 'C14_CH4_RATIO', Inst%MethaneFields(2), Ratio, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL Eval_Cached( HcoState, 'C14_CH4_PROFILE', Inst%MethaneFields(3), Flux, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    ! Use the same OH field [molecules/cm3] as the 14CO loss calculation.
    CALL Eval_Cached( HcoState, 'GLOBAL_OH', Inst%MethaneFields(4), OH, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    ! Reconstruct the 14CH4 mole fraction and apply the legacy OH rate
    ! at the current model temperature, with unit yield and no isotope effect.
    !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(SHARED) PRIVATE(I,J,L,Value) SCHEDULE(STATIC)
    DO L = 1, HcoState%Nz
    DO J = 1, HcoState%Ny
    DO I = 1, HcoState%Nx
       Value = (Surface(I,J)*Flux(I,J,L))*SurfaceScale*Ratio(I,J)
       Value = (2.45e-12_hp*EXP(-1775.0_hp/Temperature(I,J,L))*OH(I,J,L))*Value
       ! Dry air mass per unit area is dry air density times layer thickness.
       Flux(I,J,L) = Value * (MW14CO/28.97e-3_hp) * DryAirMass(I,J,L) / &
                     HcoState%Grid%AREA_M2%Val(I,J)
    ENDDO
    ENDDO
    ENDDO
    !$OMP END PARALLEL DO

  END SUBROUTINE Calc_Methane_Oxidation
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Emit_To_Tracers
!
! !DESCRIPTION: Adds one source category to total 14CO and matching
!  source tracers using HEMCO species-specific scaling.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Emit_To_Tracers( Inst, HcoState, Flux, Category, RC )
!
! !USES:
!
    USE HCO_FluxArr_Mod, ONLY : HCO_EmisAdd, HCO_EmisAdd_Checked
!
! !INPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(IN) :: Inst                  ! Extension instance
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
!
! !INPUT PARAMETERS:
!
    INTEGER, INTENT(IN) :: Category                   ! HEMCO emissions category
!
! !INPUT/OUTPUT PARAMETERS:
!
    REAL(hp), CONTIGUOUS, INTENT(INOUT) :: Flux(:,:,:) ! Layer flux [kg/m2/s]
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: N
    LOGICAL :: Surface, Checked

    Surface = Category == FireCategory .OR. Category == NmvocCategory
    Checked = .TRUE.
    IF ( HcoState%Options%NegFlag /= 2 ) THEN
       IF ( Surface ) THEN
          Checked = .NOT. ANY(Flux(:,:,1) < 0.0_hp)
       ELSE
          Checked = .NOT. ANY(Flux < 0.0_hp)
       ENDIF
    ENDIF
    DO N = 1, SIZE( Inst%SpeciesID )
       IF ( Inst%SpeciesID(N) <= 0 ) CYCLE
       IF ( Category == CosmicLSCategory ) THEN
          IF ( Inst%SpeciesCategory(N) /= Category ) CYCLE
       ELSE
          IF ( Inst%SpeciesCategory(N) /= 0 .AND. Inst%SpeciesCategory(N) /= Category ) CYCLE
       ENDIF
       IF ( Checked ) THEN
          CALL HCO_EmisAdd_Checked( HcoState, Flux, Inst%SpeciesID(N), Inst%ExtNr, Category, Surface, RC )
       ELSE
          ! Retain the existing clamp, warning, and error behavior.
          BLOCK
             REAL(hp) :: SpeciesFlux(HcoState%Nx,HcoState%Ny,HcoState%Nz)
             SpeciesFlux = Flux
             CALL HCO_EmisAdd( HcoState, SpeciesFlux, Inst%SpeciesID(N), RC, &
                               ExtNr=Inst%ExtNr, Cat=Category )
          END BLOCK
       ENDIF
       IF ( RC /= HCO_SUCCESS ) RETURN
    ENDDO

  END SUBROUTINE Emit_To_Tracers
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: HCOX_GC_14CO_Init
!
! !DESCRIPTION: Registers transported 14CO tracers and initializes the
!  requested emissions sources and their lookup tables.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE HCOX_GC_14CO_Init( HcoState, ExtName, ExtState, RC )
!
! !USES:
!
    USE, INTRINSIC :: IEEE_Arithmetic, ONLY : IEEE_Is_Finite
    USE HCO_ExtList_Mod, ONLY : GetExtNr, GetExtOpt
    USE HCO_CharTools_Mod, ONLY : HCO_CharParse
!
! !INPUT PARAMETERS:
!
    CHARACTER(LEN=*), INTENT(IN) :: ExtName           ! HEMCO extension name
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(Ext_State), POINTER :: ExtState              ! Extension state
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: ExtNr, nSpc, ReadStatus
    INTEGER, ALLOCATABLE :: HcoIDs(:)
    CHARACTER(LEN=31), ALLOCATABLE :: SpcNames(:)
    CHARACTER(LEN=2047) :: TablePath
    CHARACTER(LEN=64) :: GcrReconstruction, SmpOption
    LOGICAL :: Found, Enabled
    CHARACTER(LEN=*), PARAMETER :: Loc = 'HCOX_GC_14CO_Init'
    TYPE(MyInst), POINTER :: Inst

    ExtNr = GetExtNr( HcoState%Config%ExtList, TRIM(ExtName) )
    IF ( ExtNr <= 0 ) RETURN

    CALL HCO_ENTER( HcoState%Config%Err, Loc, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL InstCreate( ExtNr, ExtState%GC_14CO, Inst, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL Get_14CO_Tracers( HcoState, HcoIDs, SpcNames, nSpc )

    IF ( nSpc <= 0 ) THEN
       CALL HCO_ERROR( 'GC_14CO requires the 14CO species', RC, THISLOC=Loc )
       RETURN
    ENDIF
    IF ( .NOT. ANY( SpcNames == '14CO' .AND. HcoIDs > 0 ) ) THEN
       CALL HCO_ERROR( 'GC_14CO requires the 14CO species', RC, THISLOC=Loc )
       RETURN
    ENDIF
    Inst%SpeciesID = HcoIDs
    ALLOCATE( Inst%SpeciesCategory(nSpc) )
    Inst%SpeciesCategory = 0
    WHERE ( SpcNames == '14COcosmo'   ) Inst%SpeciesCategory = CosmicCategory
    WHERE ( SpcNames == '14COcosmoLS' ) Inst%SpeciesCategory = CosmicLSCategory
    WHERE ( SpcNames == '14COnmvoc' ) Inst%SpeciesCategory = NmvocCategory
    WHERE ( SpcNames == '14COch4'   ) Inst%SpeciesCategory = MethaneCategory
    WHERE ( SpcNames == '14CObb'    ) Inst%SpeciesCategory = FireCategory

    CALL GetExtOpt( HcoState%Config, ExtNr, '14CO_NMVOC_OXIDATION', &
                    OptValBool=Enabled, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. Found ) Enabled = .TRUE.
    Inst%OnlineBVOC = Enabled
    IF ( Inst%OnlineBVOC ) THEN
       CALL GetExtOpt( HcoState%Config, ExtNr, 'NMVOC CO yield', &
                       OptValHp=Inst%NmvocCoYield, Found=Found, RC=RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
       IF ( .NOT. Found ) Inst%NmvocCoYield = 0.37_hp
       IF ( .NOT. ( Inst%NmvocCoYield >= 0.0_hp .AND. Inst%NmvocCoYield <= 1.0_hp ) ) THEN
          CALL HCO_ERROR( 'NMVOC CO yield must be a fraction from 0 to 1', RC, THISLOC=Loc )
          RETURN
       ENDIF
    ENDIF

    CALL GetExtOpt( HcoState%Config, ExtNr, '14CO_CH4_OXIDATION', &
                    OptValBool=Enabled, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. Found ) Enabled = .TRUE.
    Inst%OnlineCH4 = Enabled
    IF ( Inst%OnlineCH4 ) THEN
       ExtState%TK%DoUse  = .TRUE.
       ExtState%AIR%DoUse = .TRUE.
    ENDIF

    CALL GetExtOpt( HcoState%Config, ExtNr, '14CO_BIOMASS_BURNING', &
                    OptValBool=Enabled, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. Found ) Enabled = .TRUE.
    IF ( Enabled ) THEN
       CALL Init_Biomass_Burning( Inst, HcoState, RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
    ENDIF

    CALL GetExtOpt( HcoState%Config, ExtNr, '14CO_COSMOGENIC', &
                    OptValBool=Inst%Cosmogenic, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. Found ) Inst%Cosmogenic = .TRUE.
    IF ( .NOT. Inst%Cosmogenic ) THEN
       CALL HCO_LEAVE( HcoState%Config%Err, RC )
       RETURN
    ENDIF

    IF ( ANY(Inst%SpeciesCategory == CosmicLSCategory) ) ExtState%TropLev%DoUse = .TRUE.

    CALL GetExtOpt( HcoState%Config, ExtNr, 'Solar modulation potential', &
                    OptValChar=SmpOption, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. Found ) SmpOption = ''
    SmpOption = ADJUSTL(SmpOption)
    Inst%HistoricalSmp = SmpOption == 'historical'
    IF ( .NOT. Inst%HistoricalSmp ) THEN
       ! Reject list-directed separators and repeated values before reading
       ! a single Fortran real literal.
       ReadStatus = 1
       IF ( LEN_TRIM(SmpOption) > 0 .AND. VERIFY(TRIM(SmpOption), '0123456789.+-EeDd') == 0 ) THEN
          READ(SmpOption,*,IOSTAT=ReadStatus) Inst%ConstantSmp
       ENDIF
       IF ( ReadStatus /= 0 .OR. .NOT. IEEE_Is_Finite(Inst%ConstantSmp) .OR. Inst%ConstantSmp < 0.0_hp ) THEN
          CALL HCO_ERROR( 'Solar modulation potential must be historical or a nonnegative number in MV', &
                          RC, THISLOC=Loc )
          RETURN
       ENDIF
    ENDIF

    CALL GetExtOpt( HcoState%Config, ExtNr, 'Geomagnetic cutoff reconstruction', &
                    OptValChar=GcrReconstruction, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( .NOT. Found ) THEN
       CALL HCO_ERROR( 'Set Geomagnetic cutoff reconstruction in GC_14CO', RC, THISLOC=Loc )
       RETURN
    ENDIF
    SELECT CASE ( TRIM(GcrReconstruction) )
    CASE ( 'fixed-strength-dip-pole' )
       Inst%GcrField = 'C14_GCR_FIXED'
    CASE ( 'time-dependent-dip-pole' )
       Inst%GcrField = 'C14_GCR_TIME_DEPENDENT'
    CASE ( 'time-dependent-centered-dipole' )
       Inst%GcrField = 'C14_GCR_CENTERED'
    CASE ( 'particle-backtracing' )
       Inst%GcrField = 'C14_GCR_BACKTRACING'
    CASE DEFAULT
       CALL HCO_ERROR( 'Unknown GCR reconstruction: '//TRIM(GcrReconstruction), RC, THISLOC=Loc )
       RETURN
    END SELECT

    CALL GetExtOpt( HcoState%Config, ExtNr, 'Production table', OptValChar=TablePath, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    ! The production table is static. Expand the HEMCO root token.
    CALL HCO_CharParse( HcoState%Config, TablePath, 0, 0, 0, 0, 0, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL Load_Production_Table( Inst, TablePath, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    IF ( .NOT. Inst%HistoricalSmp ) THEN
       IF ( Inst%ConstantSmp < MINVAL(Inst%Phi) .OR. Inst%ConstantSmp > MAXVAL(Inst%Phi) ) THEN
          CALL HCO_ERROR( 'Constant solar modulation potential falls outside the production table range', &
                          RC, THISLOC=Loc )
          RETURN
       ENDIF
    ENDIF

    CALL HCO_LEAVE( HcoState%Config%Err, RC )

  END SUBROUTINE HCOX_GC_14CO_Init
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Parse_Year_Schedule
!
! !DESCRIPTION: Builds an inclusive year-to-reconstruction mapping and rejects
!  malformed or overlapping ranges.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Parse_Year_Schedule( ByYear, FirstYear, LastYear, Schedule, Option, RC )
!
! !INPUT/OUTPUT PARAMETERS:
!
    CHARACTER(LEN=64), ALLOCATABLE, INTENT(OUT) :: ByYear(:) ! Selected name per year
!
! !INPUT PARAMETERS:
!
    INTEGER, INTENT(IN) :: FirstYear, LastYear        ! Supported years
    CHARACTER(LEN=*), INTENT(IN) :: Option           ! Configuration option name
    CHARACTER(LEN=*), INTENT(IN) :: Schedule          ! Comma-separated reconstruction and year ranges
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: First, Last, Delimiter, Equal, LowYear, HighYear
    CHARACTER(LEN=64) :: Name
    CHARACTER(LEN=9) :: Years
    CHARACTER(LEN=*), PARAMETER :: Digits = '0123456789'
    CHARACTER(LEN=*), PARAMETER :: NameChars = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_'
    CHARACTER(LEN=*), PARAMETER :: Loc = 'Parse_Year_Schedule (GC_14CO)'

    ALLOCATE( ByYear(FirstYear:LastYear) )
    ByYear = ''
    First = 1
    IF ( LEN(Schedule) == 0 ) GOTO 900

    DO
       Delimiter = INDEX( Schedule(First:), ',' )
       Last = LEN(Schedule)
       IF ( Delimiter > 0 ) Last = First + Delimiter - 2
       Equal = INDEX( Schedule(First:Last), '=' ) + First - 1
       IF ( Equal <= First ) GOTO 900
       IF ( LEN_TRIM(ADJUSTL(Schedule(First:Equal-1))) > LEN(Name) ) GOTO 900
       Name = ADJUSTL(Schedule(First:Equal-1))
       IF ( LEN_TRIM(Name) == 0 .OR. VERIFY(TRIM(Name),NameChars) /= 0 ) GOTO 900

       IF ( LEN_TRIM(ADJUSTL(Schedule(Equal+1:Last))) /= LEN(Years) ) GOTO 900
       Years = ADJUSTL(Schedule(Equal+1:Last))
       IF ( Years(5:5) /= '-' .OR. VERIFY(Years(1:4)//Years(6:9),Digits) /= 0 ) GOTO 900
       READ(Years(1:4),'(I4)') LowYear
       READ(Years(6:9),'(I4)') HighYear
       IF ( LowYear < FirstYear .OR. HighYear > LastYear .OR. HighYear < LowYear ) GOTO 900
       IF ( ANY(ByYear(LowYear:HighYear) /= '') ) THEN
          CALL HCO_ERROR( 'Overlapping year ranges in '//Option, RC, THISLOC=Loc )
          RETURN
       ENDIF
       ByYear(LowYear:HighYear) = Name
       IF ( Delimiter == 0 ) EXIT
       First = Last + 2
       IF ( First > LEN(Schedule) ) GOTO 900
    ENDDO
    RETURN

900 CALL HCO_ERROR( Option//': expected Name=YYYY-YYYY,Name=YYYY-YYYY', RC, THISLOC=Loc )

  END SUBROUTINE Parse_Year_Schedule
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Init_Biomass_Burning
!
! !DESCRIPTION: Reads the selected CO inventory and biomass lifetimes, then
!  builds the integral of the historical atmospheric isotope series.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Init_Biomass_Burning( Inst, HcoState, RC )
!
! !USES:
!
    USE NetCDF
    USE, INTRINSIC :: IEEE_Arithmetic, ONLY : IEEE_Is_Finite
    USE HCO_ExtList_Mod, ONLY : GetExtOpt
    USE HCO_CharTools_Mod, ONLY : HCO_CharParse
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst               ! Extension instance
    TYPE(HCO_State), POINTER :: HcoState              ! HEMCO state
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    CHARACTER(LEN=*), PARAMETER :: Loc = 'Init_Biomass_Burning (GC_14CO)'
    CHARACTER(LEN=23), PARAMETER :: LifetimeOptions(4) = &
         [ CHARACTER(LEN=23) :: 'Grass and crop lifetime', 'Forest lifetime', &
           'Peat lifetime', 'GFAS bulk lifetime' ]
    CHARACTER(LEN=2047) :: Path, Schedule
    CHARACTER(LEN=110) :: Message
    LOGICAL :: Found, Scheduled
    REAL(hp) :: Lifetime
    REAL(hp), ALLOCATABLE :: History(:,:,:)
    INTEGER :: N, Ncid, VarID, Status, Year, TimeDimID, Months

    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'Fire inventory schedule', &
                    OptValChar=Schedule, Found=Scheduled, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN

    IF ( .NOT. Scheduled ) THEN
       CALL HCO_ERROR( 'Specify a fire inventory schedule when 14CO biomass burning is enabled', RC, THISLOC=Loc )
       RETURN
    ENDIF
    CALL Parse_Year_Schedule( Inst%FireByYear, FirstFireYear, LastFireYear, &
                              TRIM(Schedule), 'Fire inventory schedule', RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    DO Year = FirstFireYear, LastFireYear
       IF ( Inst%FireByYear(Year) == '' ) CYCLE
       N = FINDLOC(FireNames,Inst%FireByYear(Year),DIM=1)
       IF ( N > 0 ) THEN
          IF ( Year >= FireFirstYears(N) .AND. Year <= FireLastYears(N) ) CYCLE
       ENDIF
       WRITE(Message,'(3A,I4)') 'Invalid fire inventory or coverage: ', TRIM(Inst%FireByYear(Year)), ' in ', Year
       CALL HCO_ERROR( Message, RC, THISLOC=Loc )
       RETURN
    ENDDO
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'GFED4_daily', OptValBool=Inst%FireDaily, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    Inst%BiomassLifetime = [ 0.0_hp, 100.0_hp, 100.0_hp, 100.0_hp ]
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'Biomass lifetime', &
                    OptValHp=Lifetime, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( Found ) Inst%BiomassLifetime = Lifetime
    DO N = 1, SIZE(Inst%BiomassLifetime)
       CALL GetExtOpt( HcoState%Config, Inst%ExtNr, TRIM(LifetimeOptions(N)), &
                       OptValHp=Lifetime, Found=Found, RC=RC )
       IF ( RC /= HCO_SUCCESS ) RETURN
       IF ( Found ) Inst%BiomassLifetime(N) = Lifetime
    ENDDO
    IF ( ANY(.NOT. IEEE_Is_Finite(Inst%BiomassLifetime)) .OR. ANY(Inst%BiomassLifetime < 0.0_hp) ) THEN
       CALL HCO_ERROR( 'Biomass lifetimes must be finite and nonnegative years', RC, THISLOC=Loc )
       RETURN
    ENDIF

    ! The same option supplies the monthly NMVOC field through HEMCO.
    CALL GetExtOpt( HcoState%Config, Inst%ExtNr, 'CarbonIsotopeHistory', &
                    OptValChar=Path, Found=Found, RC=RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    CALL HCO_CharParse( HcoState%Config, Path, 0, 0, 0, 0, 0, RC )
    IF ( RC /= HCO_SUCCESS ) RETURN
    IF ( NetCDF_Error( NF90_OPEN(TRIM(Path), NF90_NOWRITE, Ncid), RC ) ) RETURN
    ! Read the staged length so cropped and full historical files work.
    Status = NF90_INQ_DIMID( Ncid, 'time', TimeDimID )
    IF ( Status == NF90_NOERR ) Status = NF90_INQUIRE_DIMENSION( Ncid, TimeDimID, LEN=Months )
    IF ( Status == NF90_NOERR ) Status = NF90_INQ_VARID( Ncid, 'BVOC_RATIO', VarID )
    IF ( Status == NF90_NOERR ) THEN
       IF ( Months < 12 .OR. MOD(Months,12) /= 0 ) THEN
          Status = NF90_CLOSE(Ncid)
          CALL HCO_ERROR( 'Fire isotope history must contain complete years of monthly ratios', RC, THISLOC=Loc )
          RETURN
       ENDIF
       ALLOCATE( History(1,1,Months) )
       Status = NF90_GET_VAR( Ncid, VarID, History )
    ENDIF
    IF ( NetCDF_Error(Status,RC) ) THEN
       Status = NF90_CLOSE(Ncid)
       RETURN
    ENDIF
    IF ( NetCDF_Error( NF90_CLOSE(Ncid), RC ) ) RETURN
    IF ( ANY(.NOT. IEEE_Is_Finite(History)) .OR. ANY(History <= 0.0_hp) ) THEN
       CALL HCO_ERROR( 'Invalid atmospheric 14C/C ratios in fire isotope history', RC, THISLOC=Loc )
       RETURN
    ENDIF

    ALLOCATE( Inst%FireRatio(Months), Inst%FireIntegral(Months) )
    Inst%FireRatio = History(1,1,:)
    Inst%FireIntegral(1) = 0.0_hp
    DO N = 2, Months
       Inst%FireIntegral(N) = Inst%FireIntegral(N-1) + &
            0.5_hp*(Inst%FireRatio(N-1)+Inst%FireRatio(N))
    ENDDO

  END SUBROUTINE Init_Biomass_Burning
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: HCOX_GC_14CO_Final
!
! !DESCRIPTION: Releases the instance and its allocated lookup arrays.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE HCOX_GC_14CO_Final( ExtState )
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(Ext_State), POINTER :: ExtState              ! Extension state
!
!EOP
!------------------------------------------------------------------------------
!BOC
    CALL InstRemove( ExtState%GC_14CO )

  END SUBROUTINE HCOX_GC_14CO_Final
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Load_Production_Table
!
! !DESCRIPTION: Reads the NetCDF production lookup table and identifies axes
!  by physical units rather than by dimension order.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Load_Production_Table( Inst, Path, RC )
!
! !USES:
!
    USE NetCDF
    USE, INTRINSIC :: IEEE_Arithmetic, ONLY : IEEE_Is_Finite
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(INOUT) :: Inst               ! Extension instance
!
! !INPUT PARAMETERS:
!
    CHARACTER(LEN=*), INTENT(IN) :: Path              ! Path to the NetCDF lookup table
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: Ncid, VarID, AxisVar, Rank, Axis, Status
    INTEGER :: Dims(3), Lengths(3), AxisDims(1)
    CHARACTER(LEN=NF90_MAX_NAME) :: AxisName, Units
    REAL(hp), ALLOCATABLE :: Values(:)
    CHARACTER(LEN=*), PARAMETER :: Loc = 'Load_Production_Table (GC_14CO)'

    IF ( NetCDF_Error( NF90_OPEN( TRIM(Path), NF90_NOWRITE, Ncid ), RC ) ) RETURN

    ! Read each dimension's coordinate variable. Units identify the
    ! physical axes independently of dimension names and storage order.
    IF ( NetCDF_Error( NF90_INQ_VARID( Ncid, 'production', VarID ), RC ) ) GOTO 900
    IF ( NetCDF_Error( NF90_INQUIRE_VARIABLE( Ncid, VarID, NDIMS=Rank ), RC ) ) GOTO 900
    IF ( Rank /= 3 ) THEN
       CALL HCO_ERROR( 'Production variable must have three coordinate axes', RC, THISLOC=Loc )
       GOTO 900
    ENDIF
    IF ( NetCDF_Error( NF90_INQUIRE_VARIABLE( Ncid, VarID, DIMIDS=Dims ), RC ) ) GOTO 900
    DO Axis = 1, 3
       IF ( NetCDF_Error( NF90_INQUIRE_DIMENSION( Ncid, Dims(Axis), NAME=AxisName, &
                                                  LEN=Lengths(Axis) ), RC ) ) GOTO 900
       IF ( NetCDF_Error( NF90_INQ_VARID( Ncid, AxisName, AxisVar ), RC ) ) GOTO 900
       IF ( NetCDF_Error( NF90_INQUIRE_VARIABLE( Ncid, AxisVar, NDIMS=Rank ), RC ) ) GOTO 900
       IF ( Rank /= 1 .OR. Lengths(Axis) <= 0 ) THEN
          CALL HCO_ERROR( 'Invalid lookup coordinate: ' // TRIM(AxisName), RC, THISLOC=Loc )
          GOTO 900
       ENDIF
       IF ( NetCDF_Error( NF90_INQUIRE_VARIABLE( Ncid, AxisVar, DIMIDS=AxisDims ), RC ) ) GOTO 900
       IF ( AxisDims(1) /= Dims(Axis) ) THEN
          CALL HCO_ERROR( 'Lookup coordinate has the wrong dimension: ' // TRIM(AxisName), RC, THISLOC=Loc )
          GOTO 900
       ENDIF
       IF ( NetCDF_Error( NF90_GET_ATT( Ncid, AxisVar, 'units', Units ), RC ) ) GOTO 900
       ALLOCATE( Values(Lengths(Axis)), STAT=Status )
       IF ( Status /= 0 ) THEN
          CALL HCO_ERROR( 'Cannot allocate lookup coordinate', RC, THISLOC=Loc )
          GOTO 900
       ENDIF
       IF ( NetCDF_Error( NF90_GET_VAR( Ncid, AxisVar, Values ), RC ) ) GOTO 900
       IF ( .NOT. ALL( IEEE_Is_Finite(Values) ) .OR. ANY(Values < 0.0_hp) ) THEN
          CALL HCO_ERROR( 'Invalid values in lookup coordinate: ' // TRIM(AxisName), RC, THISLOC=Loc )
          GOTO 900
       ENDIF
       SELECT CASE ( TRIM(Units) )
       CASE ( 'MV' )
          IF ( Inst%SmpAxis /= 0 ) EXIT
          Inst%SmpAxis = Axis
          CALL MOVE_ALLOC( Values, Inst%Phi )
       CASE ( 'GV' )
          IF ( Inst%GcrAxis /= 0 ) EXIT
          Inst%GcrAxis = Axis
          CALL MOVE_ALLOC( Values, Inst%Rigidity )
       CASE ( 'g cm-2' )
          IF ( Inst%DepthAxis /= 0 ) EXIT
          Inst%DepthAxis = Axis
          CALL MOVE_ALLOC( Values, Inst%Depth )
       CASE DEFAULT
          CALL HCO_ERROR( 'Unsupported lookup coordinate units: ' // TRIM(Units), RC, THISLOC=Loc )
          GOTO 900
       END SELECT
    ENDDO
    IF ( MIN( Inst%SmpAxis, Inst%GcrAxis, Inst%DepthAxis ) == 0 ) THEN
       CALL HCO_ERROR( 'Expected one SMP (MV), GCR (GV), and depth (g cm-2) axis', RC, THISLOC=Loc )
       GOTO 900
    ENDIF
    Inst%DepthAscending = ALL( Inst%Depth(2:) > Inst%Depth(:SIZE(Inst%Depth)-1) )
    ALLOCATE( Inst%Production(Lengths(1),Lengths(2),Lengths(3)), STAT=Status )
    IF ( Status /= 0 ) THEN
       CALL HCO_ERROR( 'Cannot allocate 14C production table', RC, THISLOC=Loc )
       GOTO 900
    ENDIF
    IF ( NetCDF_Error( NF90_GET_VAR( Ncid, VarID, Inst%Production ), RC ) ) GOTO 900
    IF ( .NOT. ALL( IEEE_Is_Finite(Inst%Production) ) .OR. ANY(Inst%Production < 0.0_hp) ) THEN
       CALL HCO_ERROR( 'Invalid values in 14C production table', RC, THISLOC=Loc )
    ENDIF
900 CONTINUE
    IF ( NetCDF_Error( NF90_CLOSE(Ncid), RC ) ) RETURN

  END SUBROUTINE Load_Production_Table
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Nearest_Depth
!
! !DESCRIPTION: Finds the closest mass-depth coordinate. On a tie, the
!  first index wins, as with MINLOC.
!
! !INTERFACE:
!
  INTEGER FUNCTION Nearest_Depth( Inst, Depth ) RESULT(Index)
!
! !INPUT PARAMETERS:
!
    TYPE(MyInst), INTENT(IN) :: Inst                  ! Extension instance
    REAL(hp), INTENT(IN) :: Depth                     ! Atmospheric depth [g cm-2]
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: Low, High, Mid

    IF ( .NOT. Inst%DepthAscending ) THEN
       Index = MINLOC( ABS(Inst%Depth-Depth), 1 )
       RETURN
    ENDIF

    Low = 1
    High = SIZE(Inst%Depth)
    DO WHILE ( High-Low > 1 )
       Mid = (Low+High)/2
       IF ( Inst%Depth(Mid) < Depth ) THEN
          Low = Mid
       ELSE
          High = Mid
       ENDIF
    ENDDO
    Index = Low
    IF ( ABS(Inst%Depth(High)-Depth) < ABS(Inst%Depth(Low)-Depth) ) Index = High
    ! Rounded differences can tie across several coordinates for extreme depths.
    DO WHILE ( Index > 1 )
       IF ( ABS(Inst%Depth(Index-1)-Depth) /= ABS(Inst%Depth(Index)-Depth) ) EXIT
       Index = Index - 1
    ENDDO
  END FUNCTION Nearest_Depth
!EOC
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: Get_14CO_Tracers
!
! !DESCRIPTION: Selects IDs for total 14CO and source tracers from the
!  transported species list.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE Get_14CO_Tracers( HcoState, HcoIDs, SpcNames, nSpc )
!
! !INPUT PARAMETERS:
!
    TYPE(HCO_State), POINTER, INTENT(IN) :: HcoState  ! HEMCO state
!
! !OUTPUT PARAMETERS:
!
    INTEGER, ALLOCATABLE, INTENT(OUT) :: HcoIDs(:)    ! HEMCO tracer IDs
    CHARACTER(LEN=*), ALLOCATABLE, INTENT(OUT) :: SpcNames(:) ! Tracer names
    INTEGER, INTENT(OUT) :: nSpc                      ! Number of selected tracers
!
!EOP
!------------------------------------------------------------------------------
!BOC
    CHARACTER(LEN=31) :: Name, Names(HcoState%nSpc)
    INTEGER :: N, IDs(HcoState%nSpc)

    nSpc = 0
    DO N = 1, HcoState%nSpc
       Name = HcoState%Spc(N)%SpcName
       SELECT CASE ( Name )
       CASE ( '14CO' )
       CASE ( '14COcosmo', '14COcosmoLS', '14CObb', '14COch4', '14COnmvoc' )
       CASE DEFAULT
          CYCLE
       END SELECT
       nSpc = nSpc + 1
       IDs(nSpc) = HcoState%Spc(N)%HcoID
       Names(nSpc) = Name
    ENDDO
    HcoIDs = IDs(:nSpc)
    SpcNames = Names(:nSpc)
  END SUBROUTINE Get_14CO_Tracers
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: NetCDF_Error
!
! !DESCRIPTION: Reports a NetCDF failure through the HEMCO error handler.
!\\
!\\
! !INTERFACE:
!
  LOGICAL FUNCTION NetCDF_Error( Status, RC )
!
! !USES:
!
    USE NetCDF
!
! !INPUT PARAMETERS:
!
    INTEGER, INTENT(IN) :: Status                     ! NetCDF status code
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER, INTENT(INOUT) :: RC                      ! Success or failure?
!
!EOP
!------------------------------------------------------------------------------
!BOC
    NetCDF_Error = Status /= NF90_NOERR
    IF ( NetCDF_Error ) CALL HCO_ERROR( NF90_STRERROR(Status), RC, THISLOC='GC_14CO' )

  END FUNCTION NetCDF_Error
!EOC

!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: InstGet
!
! !DESCRIPTION: Finds an extension instance and optionally returns its
!  predecessor.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE InstGet ( Instance, Inst, RC, PrevInst )
!
! !INPUT PARAMETERS:
!
    INTEGER                             :: Instance   ! Extension instance number
!
! !INPUT/OUTPUT PARAMETERS:
!
    TYPE(MyInst),     POINTER           :: Inst       ! Extension instance
    INTEGER                             :: RC         ! Success or failure?
!
! !INPUT PARAMETERS:
!
    TYPE(MyInst),     POINTER, OPTIONAL :: PrevInst   ! Preceding extension instance
!
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst),     POINTER    :: PrvInst

    !=================================================================
    ! InstGet begins here!
    !=================================================================

    ! Get instance. Also archive previous instance.
    PrvInst => NULL()
    Inst    => AllInst
    DO WHILE ( ASSOCIATED(Inst) )
       IF ( Inst%Instance == Instance ) EXIT
       PrvInst => Inst
       Inst    => Inst%NextInst
    END DO
    IF ( .NOT. ASSOCIATED( Inst ) ) THEN
       RC = HCO_FAIL
       RETURN
    ENDIF

    ! Pass output arguments
    IF ( PRESENT(PrevInst) ) PrevInst => PrvInst

    ! Cleanup & Return
    PrvInst => NULL()
    RC = HCO_SUCCESS

  END SUBROUTINE InstGet
!EOC
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: InstCreate
!
! !DESCRIPTION: Creates an extension instance and adds it to the linked list.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE InstCreate ( ExtNr, Instance, Inst, RC )
!
! !INPUT PARAMETERS:
!
    INTEGER,       INTENT(IN)       :: ExtNr
!
! !OUTPUT PARAMETERS:
!
    INTEGER,       INTENT(  OUT)    :: Instance
    TYPE(MyInst),  POINTER          :: Inst
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER,       INTENT(INOUT)    :: RC
!
! !REVISION HISTORY:
!  18 Feb 2016 - C. Keller   - Initial version
!  See https://github.com/geoschem/hemco for complete history
!EOP
!------------------------------------------------------------------------------
!BOC
    TYPE(MyInst), POINTER          :: TmpInst
    INTEGER                        :: nnInst

    !=================================================================
    ! InstCreate begins here!
    !=================================================================

    ! ----------------------------------------------------------------
    ! Generic instance initialization
    ! ----------------------------------------------------------------

    ! Initialize
    Inst => NULL()

    ! Get number of already existing instances
    TmpInst => AllInst
    nnInst = 0
    DO WHILE ( ASSOCIATED(TmpInst) )
       nnInst  =  nnInst + 1
       TmpInst => TmpInst%NextInst
    END DO

    ! Create new instance
    ALLOCATE(Inst)
    Inst%Instance = nnInst + 1
    Inst%ExtNr    = ExtNr

    ! Attach to instance list
    Inst%NextInst => AllInst
    AllInst       => Inst

    ! Update output instance
    Instance = Inst%Instance

    ! ----------------------------------------------------------------
    ! Type specific initialization statements follow below
    ! ----------------------------------------------------------------

    ! Return w/ success
    RC = HCO_SUCCESS

  END SUBROUTINE InstCreate
!EOC
!------------------------------------------------------------------------------
!BOP
!
! !IROUTINE: InstRemove
!
! !DESCRIPTION: Unlinks and deallocates an extension instance.
!\\
!\\
! !INTERFACE:
!
  SUBROUTINE InstRemove( Instance )
!
! !INPUT/OUTPUT PARAMETERS:
!
    INTEGER, INTENT(INOUT) :: Instance                ! Extension instance number
!
!EOP
!------------------------------------------------------------------------------
!BOC
    INTEGER :: RC
    TYPE(MyInst), POINTER :: Inst, PrevInst

    IF ( Instance <= 0 ) RETURN
    CALL InstGet( Instance, Inst, RC, PrevInst )
    IF ( RC /= HCO_SUCCESS ) RETURN

    IF ( ASSOCIATED( PrevInst ) ) THEN
       PrevInst%NextInst => Inst%NextInst
    ELSE
       AllInst => Inst%NextInst
    ENDIF
    DEALLOCATE( Inst )
    Instance = -1

  END SUBROUTINE InstRemove
!EOC

END MODULE HCOX_GC_14CO_Mod
