module ocean_tracer_extension_mod
!
!<CONTACT EMAIL="GFDL.Climate.Model.Info@noaa.gov"> MOM5 developers
!</CONTACT>
!
!<OVERVIEW>
! Extend the surface and bottom boundary forcing of an active prognostic
! tracer onto one or more passive prognostic tracers.
!</OVERVIEW>
!
!<DESCRIPTION>
! This module makes a prognostic tracer experience exactly the same surface
! and bottom boundary conditions as another prognostic tracer, without that
! tracer feeding back onto density, pressure or the dynamics.  The tracer
! receiving the forcing is referred to here as an extension, and the tracer
! supplying it as the parent.
!
! The intended use is a passive temperature and a passive salinity that are
! advected, diffused and surface-forced identically to temp and salt, so that
! differences between the active and passive fields isolate a process of
! interest.
!
! The extension tracers themselves are NOT registered here.  They are ordinary
! prognostic tracers and are expected to be created from the field_table, for
! example through the ocean_passive tracer package, which registers a tracer
! named "passive_<name>" for every entry in its "names" list.  All tracer
! metadata (units, conversion, advection scheme, restart file) is therefore set
! in the field_table, which takes precedence over package defaults.
!
! Nothing needs to be done to keep the extensions out of the dynamics: the
! equation of state in ocean_density_mod refers only to the tracers named
! "temp" and "salt", and never loops over the tracer array.
!
! The forcing is propagated at three points:
!
! 1. ocean_tracer_extension_sbc is called at the end of flux_adjust, which is
!    after get_ocean_sbc has set the coupler fluxes AND after surface restoring
!    and flux correction have been added into the parent's stf.  Extending the
!    forcing here therefore captures the complete surface flux.  Note that stf
!    is assigned (not accumulated) for temp and salt, and is never re-zeroed
!    for other tracers, so these must be assignments and not increments.
!
! 2. ocean_tracer_extension_bbc is called at the end of get_ocean_bbc, which is
!    AFTER that routine has zeroed btf for every prognostic tracer.
!
! 3. ocean_tracer_extension_sw is called from sw_source, for extensions whose
!    parent is the temperature tracer.  The full shortwave flux is already
!    contained in stf(temp), and sw_source adds a negative tendency in the top
!    cell to redistribute the penetrating fraction downwards, so the stf and
!    the shortwave contributions must be extended together or not at all.
!
! Fields taken from the parent are those describing the boundary fluxes and the
! properties of water entering the ocean.  The exception is tpme, the tracer
! concentration in precipitation minus evaporation, which MOM sets to the
! tracer's OWN surface value, and which is therefore set from the extension's
! own field rather than taken from the parent.
!</DESCRIPTION>
!
!<NAMELIST NAME="ocean_tracer_extension_nml">
!  <DATA NAME="use_this_module" TYPE="logical">
!  Must be .true. to extend any boundary forcing.  Default use_this_module=.false.
!  </DATA>
!  <DATA NAME="debug_this_module" TYPE="logical">
!  For debugging.  Default debug_this_module=.false.
!  </DATA>
!  <DATA NAME="extension_name" TYPE="character array">
!  Names of the prognostic tracers that receive the extended boundary forcing.
!  These tracers must already exist, having been registered from the
!  field_table.  Default is blank.
!  </DATA>
!  <DATA NAME="extension_parent" TYPE="character array">
!  Names of the prognostic tracers supplying the boundary forcing, one for each
!  entry of extension_name.  Default is blank.
!  </DATA>
!  <DATA NAME="extension_shortwave" TYPE="logical">
!  Extend the penetrative shortwave heating to extensions whose parent is the
!  temperature tracer.  Default extension_shortwave=.true.
!  </DATA>
!  <DATA NAME="extension_geothermal" TYPE="logical">
!  Extend the bottom tracer flux.  Default extension_geothermal=.true.
!  </DATA>
!</NAMELIST>

use fms_mod,              only: write_version_number
use fms_mod,              only: open_namelist_file, check_nml_error, close_file
use mpp_mod,              only: input_nml_file, mpp_error, FATAL, NOTE, stdout, stdlog

use ocean_domains_mod,    only: get_local_indices
use ocean_parameters_mod, only: cp_ocean
use ocean_types_mod,      only: ocean_domain_type, ocean_grid_type, ocean_time_type
use ocean_types_mod,      only: ocean_prog_tracer_type

implicit none

private

#include <ocean_memory.h>

character(len=128) :: version = &
     '$Id: ocean_tracer_extension.F90,v 1.0 2026/07/20 00:00:00 fms Exp $'
character(len=128) :: tagname = &
     '$Name: tikal $'

logical :: module_is_initialized = .false.

public ocean_tracer_extension_init
public ocean_tracer_extension_setup
public ocean_tracer_extension_sbc
public ocean_tracer_extension_bbc
public ocean_tracer_extension_sw
public ocean_tracer_extension_parent
public ocean_tracer_extension_end

integer, parameter :: max_extensions = 10

type extension_type
   character(len=32) :: name          ! name of the tracer receiving the forcing
   character(len=32) :: parent        ! name of the tracer supplying the forcing
   integer           :: index         ! index of the extension in the T_prog array
   integer           :: parent_index  ! index of the parent in the T_prog array
   logical           :: parent_is_temp
end type extension_type
type(extension_type), dimension(max_extensions), save :: extension

integer :: num_extensions = 0

! namelist
logical                                       :: use_this_module      = .false.
logical                                       :: debug_this_module    = .false.
logical                                       :: extension_shortwave  = .true.
logical                                       :: extension_geothermal = .true.
character(len=32), dimension(max_extensions)  :: extension_name       = ' '
character(len=32), dimension(max_extensions)  :: extension_parent     = ' '

namelist /ocean_tracer_extension_nml/ use_this_module, debug_this_module,   &
                                      extension_name, extension_parent,     &
                                      extension_shortwave, extension_geothermal

contains

!#######################################################################
! <SUBROUTINE NAME="ocean_tracer_extension_init">
!
! <DESCRIPTION>
! Read the namelist and record the requested (extension, parent) name pairs.
!
! This routine performs no tracer registration.  It is called from
! ocean_tpm_init, alongside the other tracer package initialisations, so that
! the namelist is available before the prognostic tracer array is assembled.
! </DESCRIPTION>
!
subroutine ocean_tracer_extension_init(Domain, Grid, debug)

  type(ocean_domain_type), intent(in), target   :: Domain
  type(ocean_grid_type),   intent(in), target   :: Grid
  logical,                 intent(in), optional :: debug

  integer :: ioun, io_status, ierr
  integer :: ne
  integer :: stdoutunit, stdlogunit

  stdoutunit = stdout()
  stdlogunit = stdlog()

  if (module_is_initialized) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_init): module already initialized')
  endif
  module_is_initialized = .true.

  call write_version_number(version, tagname)

#ifdef INTERNAL_FILE_NML
  read (input_nml_file, nml=ocean_tracer_extension_nml, iostat=io_status)
  ierr = check_nml_error(io_status,'ocean_tracer_extension_nml')
#else
  ioun = open_namelist_file()
  read (ioun, ocean_tracer_extension_nml, iostat=io_status)
  ierr = check_nml_error(io_status, 'ocean_tracer_extension_nml')
  call close_file(ioun)
#endif
  write (stdoutunit,'(/)')
  write (stdoutunit, ocean_tracer_extension_nml)
  write (stdlogunit, ocean_tracer_extension_nml)

  if (PRESENT(debug) .and. .not. debug_this_module) then
     debug_this_module = debug
  endif

#ifndef MOM_STATIC_ARRAYS
  call get_local_indices(Domain, isd, ied, jsd, jed, isc, iec, jsc, jec)
  nk = Grid%nk
#endif

  num_extensions = 0

  if (.not. use_this_module) then
     write (stdoutunit,'(a)') &
     '==>Note from ocean_tracer_extension_mod: NOT extending boundary forcing onto any tracer.'
     call mpp_error(NOTE, &
     '==>Note: ocean_tracer_extension_mod: NOT using the tracer extension module.')
     return
  endif

  ! collect the requested pairs; a blank extension_name is skipped
  do ne = 1, max_extensions

     if (extension_name(ne) == ' ') cycle

     if (extension_parent(ne) == ' ') then
        call mpp_error(FATAL, &
        '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_init): '&
        //'no extension_parent given for '//trim(extension_name(ne)))
     endif
     if (trim(extension_name(ne)) == trim(extension_parent(ne))) then
        call mpp_error(FATAL, &
        '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_init): '&
        //'a tracer cannot extend itself: '//trim(extension_name(ne)))
     endif

     num_extensions = num_extensions + 1
     extension(num_extensions)%name           = extension_name(ne)
     extension(num_extensions)%parent         = extension_parent(ne)
     extension(num_extensions)%index          = -1
     extension(num_extensions)%parent_index   = -1
     extension(num_extensions)%parent_is_temp = .false.

  enddo

  if (num_extensions == 0) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_init): '&
     //'use_this_module=.true. but no extension_name entries were given in '&
     //'ocean_tracer_extension_nml')
  endif

  write (stdoutunit,'(a,i3,a)') &
  '==>Note from ocean_tracer_extension_mod: extending boundary forcing onto ', &
  num_extensions, ' tracer(s).'

end subroutine ocean_tracer_extension_init
! </SUBROUTINE> NAME="ocean_tracer_extension_init"


!#######################################################################
! <SUBROUTINE NAME="ocean_tracer_extension_setup">
!
! <DESCRIPTION>
! Resolve the extension and parent tracer names to indices in the T_prog array.
!
! Called from ocean_prog_tracer_init once the tracer array has been assembled
! and the tracer names are known.  A name that cannot be resolved is fatal:
! that is the intended guard against an input.nml which disagrees with the
! field_table.
! </DESCRIPTION>
!
subroutine ocean_tracer_extension_setup(T_prog)

  type(ocean_prog_tracer_type), intent(in), dimension(:) :: T_prog

  integer :: ne, nq, n, num_prog_tracers
  integer :: stdoutunit

  stdoutunit = stdout()

  if (.not. module_is_initialized) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_setup): module not initialized')
  endif
  if (.not. use_this_module) return

  num_prog_tracers = size(T_prog(:))

  do ne = 1, num_extensions

     do n = 1, num_prog_tracers
        if (T_prog(n)%name == extension(ne)%name)   extension(ne)%index        = n
        if (T_prog(n)%name == extension(ne)%parent) extension(ne)%parent_index = n
     enddo

     if (extension(ne)%index < 1) then
        call mpp_error(FATAL, &
        '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_setup): tracer '&
        //trim(extension(ne)%name)//' is not a prognostic tracer.  Check that the '&
        //'field_table registers it, for example via the ocean_passive tracer package.')
     endif
     if (extension(ne)%parent_index < 1) then
        call mpp_error(FATAL, &
        '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_setup): parent tracer '&
        //trim(extension(ne)%parent)//' is not a prognostic tracer.')
     endif

     extension(ne)%parent_is_temp = (trim(extension(ne)%parent) == 'temp')

     write (stdoutunit,'(a)') &
     '==>Note from ocean_tracer_extension_mod: tracer '//trim(extension(ne)%name)// &
     ' takes its boundary forcing from '//trim(extension(ne)%parent)//'.'

  enddo

  ! an extension may not itself be a parent: the forcing is propagated once per
  ! timestep in a single pass, so chained extensions would lag by a timestep.
  do ne = 1, num_extensions
     do nq = 1, num_extensions
        if (extension(ne)%index == extension(nq)%parent_index) then
           call mpp_error(FATAL, &
           '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_setup): tracer '&
           //trim(extension(ne)%name)//' is both an extension and a parent.  Chained '&
           //'extensions are not supported.')
        endif
     enddo
  enddo

end subroutine ocean_tracer_extension_setup
! </SUBROUTINE> NAME="ocean_tracer_extension_setup"


!#######################################################################
! <FUNCTION NAME="ocean_tracer_extension_parent">
!
! <DESCRIPTION>
! Return the T_prog index of the parent of tracer n, or -1 if tracer n is not
! an extension.
!
! This lets other modules treat an extension the same way they treat its
! parent where that matters for the tracer equation.  It is used by
! ocean_vert_mix_mod to select the same vertical diffusivity channel for an
! extension of salt as is used for salt itself, which otherwise differ
! whenever double diffusion is active.
! </DESCRIPTION>
!
function ocean_tracer_extension_parent(n) result (parent_index)

  integer, intent(in) :: n
  integer             :: parent_index

  integer :: ne

  parent_index = -1
  if (.not. use_this_module) return

  do ne = 1, num_extensions
     if (extension(ne)%index == n) then
        parent_index = extension(ne)%parent_index
        return
     endif
  enddo

end function ocean_tracer_extension_parent
! </FUNCTION> NAME="ocean_tracer_extension_parent"


!#######################################################################
! <SUBROUTINE NAME="ocean_tracer_extension_sbc">
!
! <DESCRIPTION>
! Give each extension the surface boundary forcing of its parent tracer.
!
! Called at the end of flux_adjust, so that the parent's stf already contains
! the coupler flux, the surface restoring and the flux correction.
!
! stf, and the fields describing the properties of water entering the ocean,
! are taken from the parent.  tpme is instead set from the extension's own
! surface value, mirroring what get_ocean_sbc does for temp: the concentration
! of a tracer in precipitation minus evaporation is a property of the tracer
! itself, not of its parent.
! </DESCRIPTION>
!
subroutine ocean_tracer_extension_sbc(Time, T_prog)

  type(ocean_time_type),        intent(in)                  :: Time
  type(ocean_prog_tracer_type), intent(inout), dimension(:) :: T_prog

  integer :: i, j, ne, nchild, nparent, tau

  if (.not. use_this_module) return
  if (.not. module_is_initialized) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_sbc): module not initialized')
  endif

  tau = Time%tau

  do ne = 1, num_extensions

     nchild  = extension(ne)%index
     nparent = extension(ne)%parent_index

     do j = jsc, jec
        do i = isc, iec

           ! surface tracer flux: coupler flux plus restoring plus correction
           T_prog(nchild)%stf(i,j)                 = T_prog(nparent)%stf(i,j)

           ! properties of the water entering the ocean, and its tracer flux
           T_prog(nchild)%trunoff(i,j)             = T_prog(nparent)%trunoff(i,j)
           T_prog(nchild)%tcalving(i,j)            = T_prog(nparent)%tcalving(i,j)
           T_prog(nchild)%triver(i,j)              = T_prog(nparent)%triver(i,j)
           T_prog(nchild)%runoff_tracer_flux(i,j)  = T_prog(nparent)%runoff_tracer_flux(i,j)
           T_prog(nchild)%calving_tracer_flux(i,j) = T_prog(nparent)%calving_tracer_flux(i,j)
           T_prog(nchild)%riverdiffuse(i,j)        = T_prog(nparent)%riverdiffuse(i,j)

           ! concentration in precipitation minus evaporation is the tracer's
           ! own surface value, as set for temp in get_ocean_sbc
           T_prog(nchild)%tpme(i,j)                = T_prog(nchild)%field(i,j,1,tau)

        enddo
     enddo

  enddo

end subroutine ocean_tracer_extension_sbc
! </SUBROUTINE> NAME="ocean_tracer_extension_sbc"


!#######################################################################
! <SUBROUTINE NAME="ocean_tracer_extension_bbc">
!
! <DESCRIPTION>
! Give each extension the bottom tracer flux of its parent tracer.
!
! Called at the end of get_ocean_bbc, which is after that routine has zeroed
! btf for every prognostic tracer.
! </DESCRIPTION>
!
subroutine ocean_tracer_extension_bbc(T_prog)

  type(ocean_prog_tracer_type), intent(inout), dimension(:) :: T_prog

  integer :: i, j, ne, nchild, nparent

  if (.not. use_this_module) return
  if (.not. extension_geothermal) return
  if (.not. module_is_initialized) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_bbc): module not initialized')
  endif

  do ne = 1, num_extensions

     nchild  = extension(ne)%index
     nparent = extension(ne)%parent_index

     do j = jsc, jec
        do i = isc, iec
           T_prog(nchild)%btf(i,j) = T_prog(nparent)%btf(i,j)
        enddo
     enddo

  enddo

end subroutine ocean_tracer_extension_bbc
! </SUBROUTINE> NAME="ocean_tracer_extension_bbc"


!#######################################################################
! <SUBROUTINE NAME="ocean_tracer_extension_sw">
!
! <DESCRIPTION>
! Give each temperature extension the penetrative shortwave heating applied to
! the temperature tracer.
!
! Called from sw_source after the heating has been placed in Temp%wrk1.  The
! shortwave flux is already contained in stf(temp), and with the default
! sw_frac_top=0.0 the k=1 contribution here is negative, removing the
! penetrating fraction from the top cell and depositing it below.  Extending
! stf without this term would concentrate all of the shortwave in the surface
! cell.
! </DESCRIPTION>
!
subroutine ocean_tracer_extension_sw(Temp, T_prog)

  type(ocean_prog_tracer_type), intent(in)                  :: Temp
  type(ocean_prog_tracer_type), intent(inout), dimension(:) :: T_prog

  integer :: i, j, k, ne, nchild
  real    :: cp_r

  if (.not. use_this_module) return
  if (.not. extension_shortwave) return
  if (.not. module_is_initialized) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_sw): module not initialized')
  endif

  cp_r = 1.0/cp_ocean

  do ne = 1, num_extensions

     if (.not. extension(ne)%parent_is_temp) cycle
     nchild = extension(ne)%index

     do k = 1, nk-1
        do j = jsc, jec
           do i = isc, iec
              T_prog(nchild)%th_tendency(i,j,k) = &
              T_prog(nchild)%th_tendency(i,j,k) + Temp%wrk1(i,j,k)*cp_r
           enddo
        enddo
     enddo

  enddo

end subroutine ocean_tracer_extension_sw
! </SUBROUTINE> NAME="ocean_tracer_extension_sw"


!#######################################################################
! <SUBROUTINE NAME="ocean_tracer_extension_end">
!
! <DESCRIPTION>
! Finalize the module.
! </DESCRIPTION>
!
subroutine ocean_tracer_extension_end

  if (.not. module_is_initialized) then
     call mpp_error(FATAL, &
     '==>Error in ocean_tracer_extension_mod (ocean_tracer_extension_end): module not initialized')
  endif
  module_is_initialized = .false.

end subroutine ocean_tracer_extension_end
! </SUBROUTINE> NAME="ocean_tracer_extension_end"

end module ocean_tracer_extension_mod
