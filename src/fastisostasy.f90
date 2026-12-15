module fastisostasy 
    ! Isostasy (Greek ísos "equal", stásis "standstill") is the state of 
    ! gravitational equilibrium between Earth's crust and mantle such that 
    ! the crust "floats" at an elevation that depends on its thickness and density.
    ! -- https://en.wikipedia.org/wiki/Isostasy

    ! The details of the present implementation are described in
    ! Swierczek-Jereczek et al. (2024)

    ! Note: `isos_par_load` has dependency on the nml.f90 module 
    
    use, intrinsic :: iso_fortran_env, only : input_unit, output_unit, error_unit
    use, intrinsic :: iso_c_binding
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    
    use isostasy_defs, only : sp, dp, wp, pi, isos_param_class, isos_state_class, &
        isos_domain_class, isos_out_class, isos_class, ode_class
    use green_functions
    use kelvin_function
    use isos_utils
    use lv_xlra
    use convolutions
    use ncio
    use isostasy_io
    use lv_elva
    use sealevel
    use barysealevel
    use integrators

    implicit none
    include 'fftw3.f03'

    private
    public :: isos_param_class
    public :: isos_state_class
    public :: isos_domain_class
    public :: isos_out_class
    public :: ode_class
    public :: isos_class
    public :: isos_init
    public :: isos_init_ref
    public :: isos_init_state
    public :: isos_update
    public :: isos_end
    public :: isos_restart_write
    public :: isos_restart_read
    public :: isos_write_init
    public :: isos_write_init_extended
    public :: isos_write_step
    public :: isos_write_step_extended
    public :: bsl_class
    public :: bsl_init
    public :: bsl_update
    public :: bsl_restart_write
    public :: bsl_restart_read
    public :: bsl_write_init
    public :: bsl_write_step
    public :: step_euler
    public :: step_rk4
    public :: step_bs32
    public :: step_tsit54

contains
    
    subroutine isos_init(isos, filename, group, nx_ice, ny_ice, dx, dy, rho_ice, K)

        implicit none

        type(isos_class), intent(INOUT) :: isos
        character(len=*), intent(IN)    :: filename
        character(len=*), intent(IN)    :: group
        integer,  intent(IN)  :: nx_ice
        integer,  intent(IN)  :: ny_ice
        real(wp), intent(IN)  :: dx
        real(wp), intent(IN)  :: dy

        real(wp), intent(IN), optional  :: rho_ice
        real(wp), intent(IN), optional  :: K(:, :)

        ! Local variables
        integer                 :: nx_rheo, ny_rheo, nz_rheo
        real(wp), allocatable   :: xc_rheo(:), yc_rheo(:), zc_rheo(:), depth_rheo(:)
        real(wp), allocatable   :: eta_rheo(:, :, :), stddev_eta_rheo(:, :, :)
        real(wp), allocatable   :: eta_bilin(:, :, :), stddev_eta_bilin(:, :, :)
        real(wp), allocatable   :: T_rheo(:, :)
        logical                 :: correct_distortion
        integer                 :: nbsl, i, j, l
        integer                 :: icrop1, icrop2, jcrop1, jcrop2
        real(dp), allocatable   :: buffer_n(:, :), buffer_2n(:, :), buffer_eta(:, :, :)
        real(wp)                :: D_lith_const
        integer                 :: nx_mask, ny_mask
        real(wp), allocatable   :: xc_mask(:), yc_mask(:)
        real(wp), allocatable   :: maskactive(:, :), maskactive_real(:, :)
        character(len=256)      :: string_buffer
        
        ! write(*,*) "Defining params..."
        write(*,*) "nx_ice, ny_ice: ", nx_ice, ny_ice
        call isos_par_load(isos%par, filename, group)

        if (present(K))         isos%par%correct_distortion     = .true.
        if (present(rho_ice))   isos%par%rho_ice                = rho_ice
        
        ! write(*,*) "Padding domain..."
        call init_domain_size(isos%domain, nx_ice, ny_ice, dx, dy, isos%par%min_pad)
        icrop1 = isos%domain%icrop1
        icrop2 = isos%domain%icrop2
        jcrop1 = isos%domain%jcrop1
        jcrop2 = isos%domain%jcrop2
        write(*,*) "icrop1: ", icrop1
        write(*,*) "icrop2: ", icrop2
        write(*,*) "jcrop1: ", jcrop1
        write(*,*) "jcrop2: ", jcrop2
        call convenient_calc_convolution_indices(isos%domain)

        call allocate_isos(isos, nx_ice, ny_ice, isos%par%nl)
        call init_dims(isos%domain%xc_ice, isos%domain%x_ice, isos%domain%nx_ice, dx, 1)
        call init_dims(isos%domain%yc_ice, isos%domain%y_ice, isos%domain%ny_ice, dy, 2)
        call init_dims(isos%domain%xc, isos%domain%x, isos%domain%nx, dx, 1)
        call init_dims(isos%domain%yc, isos%domain%y, isos%domain%ny, dy, 2)

        write(*,*) "Domain size initialized: nx=", isos%domain%nx, &
            ", ny=", isos%domain%ny, " (extrema xc: ", minval(isos%domain%xc), &
            maxval(isos%domain%xc), ", extrema yc: ", minval(isos%domain%yc), &
            maxval(isos%domain%yc), ")"

        write(*,*) "Ice domain size initialized: nx_ice=", isos%domain%nx_ice, &
            ", ny_ice=", isos%domain%ny_ice, " (extrema xc_ice: ", minval(isos%domain%xc_ice), &
            maxval(isos%domain%xc_ice), ", extrema yc_ice: ", minval(isos%domain%yc_ice), &
            maxval(isos%domain%yc_ice), ")"

        isos%domain%R(:, :) = 1
        isos%domain%K(:, :) = 1
        if (present(K))         isos%domain%K                   = K

        write(*,*) "Initializing FFT plans..."
        allocate(buffer_2n(2*isos%domain%nx-1, 2*isos%domain%ny-1))
        buffer_2n = 0.0
        allocate(buffer_n(isos%domain%nx, isos%domain%ny))
        buffer_n = 0.0

        isos%domain%forward_fftplan_r2r = fftw_plan_r2r_2d(isos%domain%nx, isos%domain%ny, &
            buffer_n, buffer_n, FFTW_DHT, FFTW_DHT, FFTW_ESTIMATE)

        isos%domain%backward_fftplan_r2r = fftw_plan_r2r_2d(isos%domain%nx, isos%domain%ny, &
            buffer_n, buffer_n, FFTW_DHT, FFTW_DHT, FFTW_ESTIMATE)

        isos%domain%forward_dftplan_r2c = fftw_plan_dft_r2c_2d(2*isos%domain%nx-1, &
            2*isos%domain%ny-1, buffer_2n, isos%domain%FGE, 1)

        isos%domain%backward_dftplan_c2r = fftw_plan_dft_c2r_2d(2*isos%domain%nx-1, &
            2*isos%domain%ny-1, isos%domain%FGE, buffer_2n, 1)

        write(*,*) "Initializing distorted domain..."
        isos%domain%dx_matrix = isos%domain%dx * isos%domain%K
        isos%domain%dy_matrix = isos%domain%dy * isos%domain%K
        isos%domain%A = isos%domain%dx_matrix * isos%domain%dy_matrix

        write(*,*) "Initializing physical constants..."
        isos%par%sec_per_year = 3600.0 * 24.0 * 365.25           ! [s/a]
        if (isos%par%correct_compression) then
            isos%par%compressibility_correction = 1.5 / (1 + isos%par%nu)
        else
            isos%par%compressibility_correction = 1.0
        end if
        call calc_density_correction_factor(isos%par)

        write(*,*) "Initializing lithosphere..."
        isos%domain%He_lith = isos%par%zl(1)
        call calc_homogeneous_rigidity(D_lith_const, isos%par%E, &
            isos%domain%He_lith(1, 1), isos%par%nu)
        call calc_flexural_lengthscale(isos%par%L_w, D_lith_const, &
            isos%par%rho_uppermantle, isos%par%g)
        isos%domain%D_lith = D_lith_const

        write(*,*) "Initializing elastic Green's function..."
        call calc_elastic_green(isos%domain%GE, dx=isos%domain%dx, dy=isos%domain%dx, &
            g=isos%par%g)
        call precompute_kernel(isos%domain%forward_dftplan_r2c, isos%domain%GE, &
            isos%domain%FGE, isos%domain%nx, isos%domain%ny)

        write(*,*) "Initializing gravitational Green's function..."
        call calc_z_ss_green(isos%domain%GN, isos%par%m_earth, &
            isos%par%r_earth, dx=isos%domain%dx, dy=isos%domain%dx)
        call precompute_kernel(isos%domain%forward_dftplan_r2c, isos%domain%GN, &
            isos%domain%FGN, isos%domain%nx, isos%domain%ny)

        write(*,*) "Initializing maskactive with the help of buffer..."
        isos%domain%maskactive(:, :) = .false.
        if (trim(isos%par%mask_file) .eq. "None" .or. &
            trim(isos%par%mask_file) .eq. "none" .or. &
            trim(isos%par%mask_file) .eq. "no") then
            
            if (isos%par%interactive_sealevel .eqv. .false.) then
                isos%domain%maskactive = .true.
            else if (isos%par%min_pad > 100.e3) then
                isos%domain%maskactive(icrop1:icrop2, jcrop1:jcrop2) = .true.
            else
                write(*,*) "interactive_sealevel=true requires a mask file or at least 100km of padding."
                stop
            end if
        else
            nx_mask = nc_size(isos%par%mask_file, "x")
            ny_mask = nc_size(isos%par%mask_file, "y")
            allocate(xc_mask(nx_mask))
            allocate(yc_mask(ny_mask))
            allocate(maskactive(nx_mask, ny_mask))
            allocate(maskactive_real(isos%domain%nx, isos%domain%ny))
            call nc_read(isos%par%mask_file, "x", xc_mask)
            call nc_read(isos%par%mask_file, "y", yc_mask)
            call nc_read(isos%par%mask_file, "M", maskactive)
            ! assumes a flat extension of the values if isos domain is larger
            ! than the mask domain
            call bilinear_interpolation_array(xc_mask, yc_mask, maskactive, &
                isos%domain%xc, isos%domain%yc, maskactive_real)
            where(maskactive_real .gt. 0.5) isos%domain%maskactive = .true.
        end if

        select case(isos%par%method)

        ! LV-ELRA method is being used, which allows heterogeneous value of D_Lith(x, y)
        ! and tau(x, y). ELRA is a particular case of LV-ELRA with constant values.
        case(2)
            ! write(*,*) "Using (laterally-variable) ELRA..."

            ! Calculate the Kelvin function filter
            call calc_kei_filter_2D(isos%domain%kei, isos%par%L_w, &
                isos%domain%xc, isos%domain%yc)

            ! Calculate the reference Green's function values
            call calc_viscous_green(isos%domain%GV, isos%domain%kei, &
                isos%par%L_w, D_lith_const, dx=isos%domain%dx, dy=isos%domain%dx)

            ! write(*,*) "Initialising viscous Green kernel..."
            call precompute_kernel(isos%domain%forward_dftplan_r2c, isos%domain%GV, &
                isos%domain%FGV, isos%domain%nx, isos%domain%ny)

            !# TODO: allow heterogeneous tau
            isos%domain%tau        = isos%par%tau          ! [yr]

        ! LV-ELVA method is being used, which allows heterogeneous value of D_Lith(x, y)
        ! and eta_eff(x, y). ELVA is a particular case of LV-ELVA with constant values.
        case(3)
            ! write(*,*) "Using (laterally-variable) ELVA..."
            call convenient_calc_kappa(isos%domain)

            write(*,*) "Choosing rigidity field..."

            select case(trim(isos%par%lithosphere))
            case("uniform")
                isos%domain%D_lith   = D_lith_const

            case("gaussian_plus")
                call calc_gaussian_thickness(isos%domain%He_lith, isos%par%zl(1), &
                    100e3, sign=1._wp, xc=isos%domain%xc, yc=isos%domain%yc)
                call calc_heterogeneous_rigidity(isos%domain%D_lith, isos%par%E, &
                    isos%domain%He_lith, isos%par%nu)

            case("gaussian_minus")
                call calc_gaussian_thickness(isos%domain%He_lith, isos%par%zl(1), &
                    100e3, sign=-1._wp, xc=isos%domain%xc, yc=isos%domain%yc)
                call calc_heterogeneous_rigidity(isos%domain%D_lith, isos%par%E, &
                    isos%domain%He_lith, isos%par%nu)

            case("rheology_file")

                nx_rheo = nc_size(isos%par%rheology_file, "xc")
                ny_rheo = nc_size(isos%par%rheology_file, "yc")
                allocate(xc_rheo(nx_rheo))
                allocate(yc_rheo(ny_rheo))
                allocate(T_rheo(nx_rheo, ny_rheo))
                
                call nc_read_and_scale_vec(isos%par%rheology_file, "xc", xc_rheo)
                call nc_read_and_scale_vec(isos%par%rheology_file, "yc", yc_rheo)

                write(*,*) "nx_ice, ny_ice: ", nx_ice, ny_ice
                write(*,*) "nx_rheo, ny_rheo: ", nx_rheo, ny_rheo
                write(*,*) "icrop1, icrop2: ", icrop1, icrop2
                write(*,*) "jcrop1, jcrop2: ", jcrop1, jcrop2

                call nc_read_and_scale_matrix(isos%par%rheology_file, &
                    isos%par%litho_thickness_varname, T_rheo)
                T_rheo = T_rheo * isos%par%litho_thickness_scaling

                ! assumes a flat extension of the values if isos domain is larger
                ! than the rheology domain
                call bilinear_interpolation_array(xc_rheo, yc_rheo, T_rheo, &
                    isos%domain%xc, isos%domain%yc, isos%domain%He_lith)
                write(*,*) "extrema of He_lith: ", minval(isos%domain%He_lith), &
                    maxval(isos%domain%He_lith)
                if (isos%par%rheo_smoothing_radius > 0.0_wp) then
                    call smooth_gauss_2D(isos%domain%He_lith, isos%domain%dx, &
                        isos%par%rheo_smoothing_radius)
                end if

                call calc_heterogeneous_rigidity(isos%domain%D_lith, isos%par%E, &
                    isos%domain%He_lith, isos%par%nu)

            case DEFAULT
                ! do nothing, eta was set above
                print*,'what is the default?'
                stop

            end select

            ! Everything related to layer boundaries is computed in km!
            if (isos%par%layering .eq. "parallel") then
                call calc_parallel_layerboundaries(isos%domain%boundaries, &
                    isos%domain%He_lith, isos%par%nl, isos%par%dl)
            else if (isos%par%layering .eq. "equalized") then
                call calc_equalized_layerboundaries(isos%domain%boundaries, &
                    isos%domain%He_lith, isos%par%nl, isos%par%zl)
            else if (isos%par%layering .eq. "folded") then
                call calc_folded_layerboundaries(isos%domain%boundaries, &
                    isos%domain%He_lith, isos%par%nl, isos%par%zl)
            else
                print*, "Unknown layering scheme: ", isos%par%layering
                stop
            end if

            write(*,*) "Choosing viscosity field..."
            call layered_viscosity_from_vector(isos%domain%eta, isos%par%viscosities)
            
            select case(trim(isos%par%mantle))
            case("uniform")
                ! Everything related to layer boundaries is computed in km!
                call calc_effective_viscosity(isos%domain%eta_eff, isos%domain%R, &
                    isos%domain%eta, isos%domain%kappa, isos%domain%xc, isos%domain%yc, &
                    isos%domain%boundaries, isos%par)

            case("gaussian_plus")
                call calc_gaussian_viscosity(isos%domain%eta_eff, &
                    isos%par%viscosities(1), +1._wp, xc=isos%domain%xc, yc=isos%domain%xc)

            case("gaussian_minus")
                call calc_gaussian_viscosity(isos%domain%eta_eff, &
                    isos%par%viscosities(1), -1._wp, xc=isos%domain%xc, yc=isos%domain%yc)

            case("rheology_file")
                write(*,*) "Reading rheology file..."
                
                write(*,*) "Reading rheology coordinates..."
                nz_rheo = nc_size(isos%par%rheology_file, "zc")
                allocate(zc_rheo(nz_rheo))
                call nc_read_and_scale_vec(isos%par%rheology_file, "zc", zc_rheo)

                write(*,*) "Deriving rheology depth..."
                ! depth needs to be in increasing order for interpolation along z
                allocate(depth_rheo(nz_rheo))
                do i = 1, nz_rheo
                    depth_rheo(i) = zc_rheo(nz_rheo) - zc_rheo(nz_rheo-i+1)
                end do
                write(*,*) "depth rheo: ", depth_rheo

                write(*,*) "Allocating rheology arrays..."
                allocate(eta_rheo(nx_rheo, ny_rheo, nz_rheo))
                allocate(stddev_eta_rheo(nx_rheo, ny_rheo, nz_rheo))
                allocate(eta_bilin(isos%domain%nx, isos%domain%ny, nz_rheo))
                allocate(stddev_eta_bilin(isos%domain%nx, isos%domain%ny, nz_rheo))

                write(*,*) "Reading log10 viscosity..."
                call nc_read(isos%par%rheology_file, isos%par%log10_viscosity_varname, eta_rheo)

                write(*,*) "Interpolating log10 viscosity..."
                do i = 1, nz_rheo
                    ! assumes a flat extension of the values if isos domain is larger
                    ! than the rheology domain
                    call bilinear_interpolation_array(xc_rheo, yc_rheo, &
                        eta_rheo(:, :, nz_rheo-i+1), isos%domain%xc, &
                        isos%domain%yc, eta_bilin(:, :, i))
                end do
                
                select case(trim(isos%par%viscosity_scaling_method))
                case("stddev")
                    ! assumes a flat extension of the values if isos domain is larger
                    ! than the rheology domain
                    call nc_read(isos%par%rheology_file, isos%par%stddev_log10_viscosity_varname, &
                        stddev_eta_rheo)
                    do i = 1, nz_rheo
                        call bilinear_interpolation_array(xc_rheo, yc_rheo, &
                            stddev_eta_rheo(:, :, nz_rheo-i+1), isos%domain%xc, &
                            isos%domain%yc, stddev_eta_bilin(:, :, i))
                    end do
                    eta_bilin = eta_bilin + isos%par%viscosity_scaling * stddev_eta_bilin
                end select

                where (eta_bilin < 16) eta_bilin = 16
                where (eta_bilin > 23) eta_bilin = 23
                ! eta_ext = 21
                ! eta_ext(icrop1:icrop2, jcrop1:jcrop2, :) = eta_bilin(:, :, :)

                ! write(*,*) "extrema of depth: ", minval(depth), maxval(depth)
                ! write(*,*) "extrema of boundaries: ", minval(isos%domain%boundaries), maxval(isos%domain%boundaries)
                ! write(*,*) "extrema of log10 eta raw: ", minval(eta_bilin), maxval(eta_bilin)
                write(*,*) "depth_rheo: ", depth_rheo
                write(*,*) "Interpolating viscosity vertically..."
                do l = 1, isos%par%nl
                    do i = 1, isos%domain%nx
                    do j = 1, isos%domain%ny
                        call interp_0d(depth_rheo, eta_bilin(i, j, :), &
                            isos%domain%boundaries(i, j, l), &
                            isos%domain%eta(i, j, l))

                    end do
                    end do
                    write(*,*) "isos_init:: eta extrema at layer ", l, &
                        minval(isos%domain%eta(:, :, l)), maxval(isos%domain%eta(:, :, l))
                end do

                isos%domain%eta = 10. ** (isos%domain%eta)

                write(*,*) "Computing effective viscosity..."
                call calc_effective_viscosity(isos%domain%eta_eff, isos%domain%R, &
                    isos%domain%eta, isos%domain%kappa, isos%domain%xc, isos%domain%yc, &
                    isos%domain%boundaries, isos%par)
                if (isos%par%rheo_smoothing_radius > 0.0_wp) then
                    call smooth_gauss_2D(isos%domain%eta_eff, isos%domain%dx, &
                        isos%par%rheo_smoothing_radius)
                end if
                write(*,*) "extrema of eta_eff: ", minval(isos%domain%eta_eff), maxval(isos%domain%eta_eff)

            case DEFAULT
                ! do nothing, eta was set above
                print*,'what is the default?' 
                stop
            end select

            select case(trim(isos%par%viscosity_scaling_method))
            case("min")
                isos%domain%eta_eff(:, :) = minval(isos%domain%eta_eff)
            case("scale")
                isos%domain%eta_eff = isos%domain%eta_eff * isos%par%viscosity_scaling
            case("max")
                isos%domain%eta_eff = maxval(isos%domain%eta_eff)
            case("stddev")
                write(*,*) "isos_init:: viscosity perturbed by standard deviation above."
            case DEFAULT
                write(*,*) "isos_init:: using effectve viscosity as is."
            end select

            isos%domain%eta_eff = isos%domain%eta_eff * &
                isos%par%compressibility_correction

            isos%domain%eta_eff = exp(log10(isos%par%eta_ref / isos%domain%eta_eff)) * &
                isos%domain%eta_eff

        case DEFAULT

            isos%domain%tau         = isos%par%tau          ! [yr]
            isos%domain%maskactive  = .true.

            ! Set elastic length scale to zero (not used)
            isos%par%L_w = 0.0
            
        end select
        
        call isos_init_summary(isos)

        ! Set time to very large value in the future 
        isos%par%time_diagnostics = 1e10
        isos%par%time_prognostics = 1e10

        ! Initialize all values to zero initially for safety
        call zero_init_state(isos%now, z_bed_background=1e6_wp)
        call zero_init_state(isos%ref, z_bed_background=1e6_wp)

        ! Initially the reference state has not been defined
        isos%par%ref_was_set = .FALSE.

        ! write(*,*) "out%He_lith", size(isos%out%He_lith, 1), size(isos%out%He_lith, 2)
        ! write(*,*) "out%He_lith", size(isos%out%He_lith, 1), size(isos%out%He_lith, 2)

        ! write(*,*) "isos_init:: complete." 

        return
    end subroutine isos_init

    subroutine isos_init_summary(isos)
        implicit none
        type(isos_class), intent(IN) :: isos

        write(*,*) "isos_init:: summary"
        write(*,*) "    E               : ",    isos%par%E 
        write(*,*) "    nu              : ",    isos%par%nu
        write(*,*) "    rho_ice         : ",    isos%par%rho_ice
        write(*,*) "    rho_seawater    : ",    isos%par%rho_seawater
        write(*,*) "    rho_water       : ",    isos%par%rho_water
        write(*,*) "    rho_uppermantle : ",    isos%par%rho_uppermantle
        write(*,*) "    rho_litho       : ",    isos%par%rho_litho
        write(*,*) "    g               : ",    isos%par%g
        write(*,*) "    r_earth         : ",    isos%par%r_earth
        write(*,*) "    m_earth         : ",    isos%par%m_earth
        
        write(*,*) "    range(eta_eff):  ", minval(isos%domain%eta_eff),    maxval(isos%domain%eta_eff) 
        write(*,*) "    range(He_lith):  ", minval(isos%domain%He_lith),    maxval(isos%domain%He_lith)
        
        write(*,*) "    L_w (m):      ", isos%par%L_w
        write(*,*) "    nx:           ", isos%domain%nx
        write(*,*) "    ny:           ", isos%domain%ny
        write(*,*) "    dx (m):       ", isos%domain%dx
        write(*,*) "    dy (m):       ", isos%domain%dy

        write(*,*) "    range(kei): ", minval(isos%domain%kei),     maxval(isos%domain%kei)
        write(*,*) "    range(GV):  ", minval(isos%domain%GV),      maxval(isos%domain%GV)
        write(*,*) "    range(GE):  ", minval(isos%domain%GE),      maxval(isos%domain%GE)
        write(*,*) "    range(GN):  ", minval(isos%domain%GN),      maxval(isos%domain%GN)
    end subroutine isos_init_summary

    subroutine zero_init_state(state, z_bed_background)
        implicit none

        type(isos_state_class), intent(INOUT)   :: state
        real(wp), intent(IN), optional :: z_bed_background

        ! This is then changed by isos_init_state
        if (present(z_bed_background)) then
            state%z_bed = z_bed_background
        else
            state%z_bed = 0.0
        end if

        state%bsl               = 0.0
        state%deltaV_bsl        = 0.0
        state%dbsl_total        = 0.0
        state%V_af              = 0.0
        state%V_den             = 0.0
        state%V_pov             = 0.0

        state%dwdt              = 0.0
        state%w                 = 0.0
        state%w_equilibrium     = 0.0
        state%we                = 0.0

        state%Haf               = 0.0
        state%Hice              = 0.0

        state%z_ss              = 0.0
        state%dz_ss             = 0.0
        state%canom_ice         = 0.0
        state%canom_seawater    = 0.0
        state%canom_litho       = 0.0
        state%canom_mantle      = 0.0
        state%canom_load        = 0.0
        state%canom_full        = 0.0
        state%mass_anom         = 0.0

        state%maskocean         = .false.
        state%maskgrounded      = .false.
        state%maskcontinent     = .false.

    end subroutine zero_init_state

    subroutine isos_init_ref(isos, z_bed, H_ice, bsl, dz_ss)
        ! Set reference state from external fields with [nxo,nyo] dimensions

        implicit none

        type(isos_class), intent(INOUT) :: isos
        real(wp), intent(IN) :: z_bed(:, :)                 ! [m] Bedrock elevation
        real(wp), intent(IN) :: H_ice(:, :)                 ! [m] Ice thickness
        real(wp), intent(IN), optional :: bsl               ! [a] Barystatic sea level
        real(wp), intent(IN), optional :: dz_ss(:, :)       ! [m] Sea surface perturbation
        
        isos%ref%z_bed = 1e6
        isos%ref%Hice  = 0.0

        call out2in(isos%ref%z_bed, z_bed, isos%domain)
        call out2in(isos%ref%Hice,  H_ice, isos%domain)
        if (present(bsl))   isos%ref%bsl   = bsl
        if (present(dz_ss)) isos%ref%dz_ss = dz_ss
        ! No need to set w, we, dz_ss and bsl to 0 because `zero_init_state(isos%ref)` in isos_init()

        ! Now the reference state has been defined
        isos%par%ref_was_set = .TRUE.

        return

    end subroutine isos_init_ref

    ! subroutine set_initialstate_as_ref(isos)
    !     implicit none
    !     type(isos_class), intent(INOUT) :: isos

    !     isos%ref%bsl = isos%now%bsl
    !     isos%ref%Hice = isos%now%Hice
    !     isos%ref%Haf  = isos%now%Haf
    !     isos%ref%w = isos%now%w
    !     isos%ref%we = isos%now%we

    !     isos%ref%z_bed = isos%now%z_bed
    !     isos%ref%z_ss = isos%now%z_ss
    !     isos%ref%dz_ss = isos%now%dz_ss
    !     isos%ref%maskocean = isos%now%maskocean
    !     isos%ref%maskgrounded = isos%now%maskgrounded
    !     isos%ref%maskcontinent = isos%now%maskcontinent

    ! end subroutine set_initialstate_as_ref

    subroutine isos_init_state(isos, z_bed, H_ice, time, bsl)

        implicit none
        
        type(isos_class), intent(INOUT) :: isos
        real(wp), intent(IN) :: z_bed(:, :)                 ! [m] Current bedrock elevation
        real(wp), intent(IN) :: H_ice(:, :)                 ! [m] Current ice thickness
        real(wp), intent(IN) :: time                        ! [a] Initial time
        type(bsl_class), intent(INOUT) :: bsl

        logical  :: td_restored, ode_restored
        real(wp) :: dt_restored

        td_restored = .false.
        ode_restored = .false.
        isos%now%bsl = bsl%bsl_now

        ! write(*,*) "BSL ref: ", isos%ref%bsl
        if (isos%par%use_restart) then
            ! write(*,*) "Reading restart file..."
            isos%par%time_diagnostics = -huge(1.0_wp)   ! sentinel: stays if absent from file
            isos%ode%dt = -1.0_wp                        ! sentinel: stays if absent from file
            call isos_restart_read(isos, isos%par%restart,time)
            td_restored = (isos%par%time_diagnostics > -huge(1.0_wp))
            ode_restored = (isos%ode%dt > 0.0_wp)

            ! Reference state has been set via the restart file
            isos%par%ref_was_set = .TRUE.

            ! Refresh only the ice load from the (externally owned) H_ice; keep the
            ! isostasy-owned z_bed exactly as restored. Round-tripping z_bed through
            ! the ice grid (as extendice2isostasy does) is not identity and would
            ! perturb Haf -> V_af -> deltaV_bsl, breaking bsl continuity.
            isos%now%Hice = 0.0_wp
            call out2in(isos%now%Hice, H_ice, isos%domain)

        else
            call out2in(isos%now%z_bed, z_bed, isos%domain)
            call out2in(isos%now%Hice,  H_ice, isos%domain)

            if (.not. isos%par%ref_was_set) then
                call isos_init_ref(isos, z_bed, H_ice, isos%now%bsl, isos%now%dz_ss)
                write(*,*) "isos_init_state:: reference state was set to initial state."
            end if

            ! now%dz_ss is the total perturbation (reference + response to the mass
            ! anomaly). The response is computed at the first diagnostic update.
            isos%now%dz_ss = isos%ref%dz_ss

        end if

        ! z_ss is a diagnostic of each state's own bsl and dz_ss (also on restart,
        ! where it is not read from file).
        call calc_z_ss(isos%ref)
        call calc_z_ss(isos%now)

        call calc_Haf(isos%ref, isos%par)
        call calc_Haf(isos%now, isos%par)

        call calc_masks(isos%ref)
        call calc_masks(isos%now)

        ! Define initial time of isostasy model
        isos%par%time_prognostics = time

        ! Schedule of the diagnostics (elastic displacement, dz_ss): isos_update
        ! refreshes them once time exceeds time_diagnostics (by 1e-3) and then
        ! advances time_diagnostics by dt_diagnostics.
        if (isos%par%use_restart) then
            ! Restart: keep the restored schedule, so the refreshes happen at the
            ! same times as in an uninterrupted run. Older restart files lack it:
            ! anchor it at the restart time, which keeps the restored we/dz_ss in
            ! the rebuild below and refreshes them at the first step.
            if (.not. td_restored) isos%par%time_diagnostics = time
        else
            ! Cold start: compute the diagnostics of the initial state in the
            ! update below rather than at the first step, so that they are
            ! consistent with the initial load from the start. Otherwise dz_ss
            ! would appear at the first step and enter deltaV_bsl as a spurious
            ! change. The later diagnostic schedule is unchanged.
            isos%par%time_diagnostics = time - max(isos%par%dt_diagnostics, 1.e-2_wp)
        end if

        ! Initialize the ODE solver state at the current time BEFORE the diagnostic
        ! update below. The integrators advance `while (ode%t < tf)`, so with
        ! ode%t == time the update rebuilds the diagnostics/output without stepping
        ! the viscous displacement forward. This matters on a restart, where
        ! isos%now%w is already the saved state and must not be advanced again.
        isos%ode%t = time
        isos%ode%x = isos%now%w
        if (ode_restored) then
            select case(trim(isos%par%dt_method))
            case("euler", "rk4")
                ! Fixed-step methods: the step size comes from the namelist, so a
                ! smaller dt_init given for the restarted run must take effect.
                ! The restored value is kept when smaller: euler permanently
                ! shortens ode%dt to land on coupling times, and a continuous run
                ! would keep that shorter step too.
                dt_restored = isos%ode%dt
                isos%ode%dt = min(dt_restored, isos%par%dt_init)
                write(*,"(a,3(g0.6,a))") " isos_init_state:: restart, "// &
                    trim(isos%par%dt_method)//": ode%dt = min(restored, dt_init) = min(", &
                    dt_restored, ", ", isos%par%dt_init, ") = ", isos%ode%dt, " yr"
            case DEFAULT
                ! Adaptive methods: dt_init only seeds a cold start. Keep the
                ! restored step so the restart takes the same steps as a
                ! continuous run (dt_max still caps it in the integrator).
                write(*,"(a,2(g0.6,a))") " isos_init_state:: restart, "// &
                    trim(isos%par%dt_method)//": using restored ode%dt = ", isos%ode%dt, &
                    " yr (dt_init = ", isos%par%dt_init, " yr not used)"
            end select
        else
            isos%ode%dt = isos%par%dt_init
            isos%ode%lambda_max = -1.0_wp   ! sentinel: step_rkc (re)computes it on the first call
            isos%ode%t_lambda_max = time
        end if

        ! Rebuild diagnostics/output from the (initial or restored) state. On a
        ! restart this runs at time == time_prognostics with use_restart, so
        ! isos_update leaves the prognostic bsl and the restored V_old baseline
        ! untouched (see isos_update).
        ! On a cold start the initial state generally differs from the reference
        ! state, so its volume contributions are not zero. They are the baseline
        ! V_old, not a change: seed them before the update (so that deltaV_bsl = 0
        ! and bsl stays at its initial value) and again after it (to include the
        ! initial z_bed and dz_ss computed by the update).
        if (.not. isos%par%use_restart) call seed_sl_contributions(isos)
        call isos_update(isos, H_ice, time, bsl)
        if (.not. isos%par%use_restart) call seed_sl_contributions(isos)

        if ((minval(isos%domain%tau) .le. 0.0) .and. (isos%par%method .le. 2)) then
            write(error_unit,*) "isos_init_state:: Error: tau initialized with zero values present. &
            &This will lead to the model crashing."
        end if

        call isos_init_state_summary(isos)

        return

    end subroutine isos_init_state
    
    subroutine isos_init_state_summary(isos)
        implicit none
        type(isos_class), intent(IN) :: isos
        write(*,*) "isos_init_state:: summary"

        write(*,*) "    Initial time:   ",  isos%par%time_prognostics
        write(*,*) "    range(He_lith): ",  minval(isos%domain%He_lith), maxval(isos%domain%He_lith)
        write(*,*) "    range(tau):     ",  minval(isos%domain%tau), maxval(isos%domain%tau)
        write(*,*) "    range(w):       ",  minval(isos%now%w), maxval(isos%now%w)
        write(*,*) "    range(w_eq):    ",  minval(isos%now%w_equilibrium), maxval(isos%now%w_equilibrium)
        write(*,*) "    range(z_bed):   ",  minval(isos%now%z_bed), maxval(isos%now%z_bed)
        write(*,*) "isos_init_state:: complete."
    end subroutine isos_init_state_summary


    function get_dwdt(w, t, isos) result(dwdt)
        real(wp), intent(IN), dimension(:, :) :: w
        real(wp), intent(IN) :: t
        real(wp), dimension(size(w,1), size(w,2)) :: dwdt
        type(isos_class), intent(INOUT) :: isos
    
        ! Evaluate at the stage state `w`, not the start-of-step state
        isos%now%w = w
        call calc_columnanoms_mantle(isos)

        ! write(*,*) "isos_update:: Update 7"
        ! Step 1: diagnose equilibrium displacement and rate of bedrock uplift
        select case(isos%par%method)

        ! Case 0 turns off vertical displacement
        case(0)

            isos%now%w_equilibrium = 0.0
            isos%now%dwdt = 0.0

        ! LLRA
        case(1)
            call calc_llra_equilibrium(isos%now%w_equilibrium, &
                isos%now%canom_load, isos%par%rho_uppermantle)
            call calc_asthenosphere_relax(isos%now%dwdt, isos%now%w, &
                isos%now%w_equilibrium, isos%domain%tau)

        ! LV-ELRA (Coulon et al. 2021).
        ! Gives ELRA (LeMeur and Huybrechts 1996) if tau = const.
        case(2)

            call precomputed_fftconvolution(isos%now%w_equilibrium, isos%domain%FGV, &
                -isos%now%canom_load * isos%par%g * isos%domain%K ** 2.0, &
                isos%domain%i1, isos%domain%i2, &
                isos%domain%j1, isos%domain%j2, isos%domain%offset, &
                isos%domain%nx, isos%domain%ny, &
                isos%domain%forward_dftplan_r2c, isos%domain%backward_dftplan_c2r)

            call apply_zerobc_at_corners(isos%now%w_equilibrium, isos%domain%nx, &
                isos%domain%ny)
            call calc_asthenosphere_relax(isos%now%dwdt, isos%now%w, &
                isos%now%w_equilibrium, isos%domain%tau)

        ! LV-ELVA (Swierczek-jereczek et al. 2024).
        ! Gives ELVA (Bueler et al. 2007) if eta = const.
        case(3)
            call calc_columnanoms_full(isos)
            call calc_lvelva(isos%now%dwdt, isos%now%w, isos%now%canom_full, &
                isos%domain%maskactive, isos%par%g, isos%par%nu, isos%domain%D_lith, &
                isos%domain%eta_eff, isos%domain%kappa, isos%domain%R, &
                isos%domain%nx, isos%domain%ny, &
                isos%domain%dx_matrix, isos%domain%dy_matrix, isos%par%sec_per_year, &
                isos%domain%forward_fftplan_r2r, isos%domain%backward_fftplan_r2r)
        end select

        dwdt = isos%now%dwdt
    end function get_dwdt

    subroutine isos_update(isos, H_ice, time, bsl, dwdt_corr)

        implicit none

        type(isos_class), intent(INOUT) :: isos
        real(wp), intent(IN)            :: H_ice(:, :)      ! [m] Current ice thickness
        real(wp), intent(IN)            :: time             ! [a] Current time
        type(bsl_class), intent(INOUT)  :: bsl

        real(wp), intent(IN), optional  :: dwdt_corr(:, :) ! [m/yr] Basal topography displacement rate (ie, to relax from low resolution to high resolution)

        ! Local variables
        real(wp) :: dt, dt_now
        integer  :: n, nstep
        logical  :: update_diagnostics
        logical  :: is_replay

        real(wp), allocatable :: dwdt_corr_ext(:,:)

        ! Detect the restart-time replay. On a restart the driver re-runs the
        ! step at time_init (tstep_update leaves time == time_init when
        ! ts%n == 0) and isos_init_state rebuilds diagnostics at that same time.
        ! Both replay a step the uninterrupted run has already completed. Yelmo
        ! is idempotent there (internal dt == 0), so isostasy must be too: a
        ! replay neither advances the prognostic bsl (else bsl double-counts one
        ! coupling step) nor refreshes the diagnostics (else the restored
        ! diagnostics schedule is shifted). On a COLD start the ts%n == 0
        ! iteration is a genuine first step (Yelmo integrates), so it is NOT a
        ! replay -- hence the use_restart qualifier.
        is_replay = (isos%par%use_restart .and. time <= isos%par%time_prognostics)

        ! write(*,*) "isos_update:: updating ice thickness..."
        isos%now%Hice = 0.0
        call out2in(isos%now%Hice, H_ice, isos%domain)
        ! write(*,*) "Extrema of H_ice: ", minval(H_ice), maxval(H_ice)

        ! write(*,*) "isos_update:: updating correction..."
        allocate(dwdt_corr_ext(isos%domain%nx,isos%domain%ny))
        dwdt_corr_ext = 1.0
        if (present(dwdt_corr)) then
            call out2in(dwdt_corr_ext, dwdt_corr, isos%domain)
        end if
        ! write(*,*) "Extrema of dwdt_corr: ", minval(dwdt_corr_ext), maxval(dwdt_corr_ext)

        ! write(*,*) "isos_update:: Update 1"
        ! calc_sl_contributions works on the fixed-bsl sea surface and computes
        ! its own height above floatation, so it does not depend on now%Haf/z_ss.
        ! It recomputes the volume contributions AND rolls the
        ! V_old baseline forward, so it must be gated together with the advance.
        ! When suppressed (the restart redo / isos_init_state rebuild on a
        ! restart) the restored V_af/V_den/V_pov are the correct V_old and must be
        ! preserved: isostasy is coupled before the ice sheet, so the restart-time
        ! ice is already one coupling step ahead of what the last real update saw.
        ! Recomputing here would zero out the first real step's deltaV_bsl.
        if (.not. is_replay) then
            call calc_sl_contributions(isos)

            if (trim(bsl%method) .eq. "fastiso") then
                bsl%bsl_now = bsl%bsl_now - isos%now%deltaV_bsl / bsl%A_ocean_now
                ! minus sign because what goes into ice sheet goes out of ocean.
            end if

            if (trim(bsl%method) .eq. "mixed") then
                isos%now%dbsl_total = isos%now%dbsl_total + isos%now%deltaV_bsl / bsl%A_ocean_now
                bsl%bsl_now = bsl%bsl_now - isos%now%dbsl_total
                ! minus sign because what goes into ice sheet goes out of ocean.
            end if
        end if

        isos%now%bsl = bsl%bsl_now
        call calc_z_ss(isos%now)
        call calc_Haf(isos%now, isos%par)

        ! write(*,*) "isos_update:: updating diagnostic bool..."
        ! Only update diagnostics if enough time has passed (to save on computations).
        ! Never on a replay: the uninterrupted run did not refresh again at the
        ! restart time. This matters when dt_diagnostics < coupling dt, where the
        ! schedule lags and the restored time_diagnostics can lie before the
        ! restart time; the restored we/dz_ss are then kept until the first step.
        if ((.not. is_replay) .and. (time - isos%par%time_diagnostics .ge. 1e-3)) then
            update_diagnostics = .TRUE.
            isos%par%time_diagnostics = isos%par%time_diagnostics + isos%par%dt_diagnostics
        else
            update_diagnostics = .FALSE.
        end if

        ! write(*,*) "isos_update:: Update 2"
        call calc_masks(isos%now)
        call calc_columnanoms_ice(isos)
        call calc_columnanoms_seawater(isos)
        call calc_columnanoms_load(isos)

        ! write(*,*) "isos_update:: Update 3"
        if (update_diagnostics) then
            if (isos%par%include_elastic) then
                call precomputed_fftconvolution(isos%now%we, isos%domain%FGE, &
                    isos%now%canom_load * isos%par%g * isos%domain%K ** 2.0, &
                    isos%domain%i1, isos%domain%i2, &
                    isos%domain%j1, isos%domain%j2, isos%domain%offset, &
                    isos%domain%nx, isos%domain%ny, &
                    isos%domain%forward_dftplan_r2c, isos%domain%backward_dftplan_c2r)
            else
                isos%now%we = 0.0_wp
            end if
            ! write(*,*) "Extrema of we: ", minval(isos%now%we), maxval(isos%now%we)
        endif

        ! write(*,*) "isos_update:: Update 4"
        call calc_columnanoms_lithosphere(isos)
        call calc_columnanoms_full(isos)
        call calc_mass_anom(isos)
        ! call nan_check(isos,2)

        ! write(*,*) "isos_update:: Update 5"
        if (update_diagnostics) then
            if (isos%par%heterogeneous_ssh) then
                call precomputed_fftconvolution(isos%now%dz_ss, isos%domain%FGN, &
                    isos%now%mass_anom, isos%domain%i1, isos%domain%i2, &
                    isos%domain%j1, isos%domain%j2, isos%domain%offset, &
                    isos%domain%nx, isos%domain%ny, &
                    isos%domain%forward_dftplan_r2c, isos%domain%backward_dftplan_c2r)
                ! Total perturbation = reference + response to the mass anomaly
                isos%now%dz_ss = isos%ref%dz_ss + isos%now%dz_ss
            else
                isos%now%dz_ss = isos%ref%dz_ss
            end if
        end if

        ! write(*,*) "isos_update:: Update 6"
        call calc_z_ss(isos%now)
        call calc_Haf(isos%now, isos%par)
        call calc_masks(isos%now)
        call calc_columnanoms_seawater(isos)
        call calc_columnanoms_load(isos)

        select case(trim(isos%par%dt_method))
        case("euler")
            call step_euler(get_dwdt, time, isos%ode, isos)

        case("rk4")
            call step_rk4(get_dwdt, time, isos%ode, isos)

        case("bs32")
            call step_bs32(get_dwdt, time, isos%ode, isos)

        case("tsit54")
            call step_tsit54(get_dwdt, time, isos%ode, isos)

        case("rkc")
            call step_rkc(get_dwdt, time, isos%ode, isos)

        case DEFAULT

            write(error_unit,*) ""
            write(error_unit,*) "step:: Error: method not recognized."
            write(error_unit,*) "method = ", isos%par%dt_method
            stop
        end select
        
        call apply_zerobc_at_corners(isos%now%w, isos%domain%nx, isos%domain%ny)
        call calc_columnanoms_mantle(isos)
        isos%now%z_bed = isos%ref%z_bed + isos%now%w + isos%now%we
        isos%par%time_prognostics = time
        call check_isos_instabilities(isos%now)
        call cropstate2out(isos%out, isos%now, isos%domain)

        ! ajr, diagnostics
        if (ieee_is_nan(maxval(isos%now%z_bed)) .or. ieee_is_nan(maxval(isos%out%z_bed))) then
            write(error_unit,*) "isos_update:: Error: NaNs detected."
            write(error_unit,*) "now%z_bed: ", minval(isos%now%z_bed), maxval(isos%now%z_bed)
            write(error_unit,*) "out%z_bed: ", minval(isos%out%z_bed), maxval(isos%out%z_bed)
            stop
        end if

        return
    end subroutine isos_update

    subroutine check_isos_instabilities(isos_state)

        implicit none
        type(isos_state_class), intent(IN) :: isos_state

        ! call large_check(isos_state%Haf, 1e6_wp, "Haf")
        call large_check(isos_state%w, 1e5_wp, "w")
        call large_check(isos_state%we, 1e5_wp, "we")
        call large_check(isos_state%w_equilibrium, 1e5_wp, "w_equilibrium")
        call large_check(isos_state%dz_ss, 1e3_wp, "dz_ss")
        
    end subroutine check_isos_instabilities

    subroutine large_check(X, threshold, varname)
        implicit none
        real(wp), intent(IN) :: X(:, :)
        real(wp), intent(IN) :: threshold
        character(len=*), intent(IN), optional :: varname

        if (maxval(abs(X)) .gt. threshold) then
            write(error_unit,*) "large_check:: Error: Large values detected in array ", trim(varname)
            write(error_unit,*) "Maximum value: ", maxval(abs(X))
            write(error_unit,*) "Threshold: ", threshold
            stop
        end if
    end subroutine large_check

    subroutine nan_check(isos,step)
        implicit none
        type(isos_class), intent(IN) :: isos
        integer, intent(IN) :: step
        write(error_unit,"(a12,i4,10g10.3)") "nan-check: ", step, maxval(isos%now%z_bed), &
            maxval(isos%now%we),maxval(isos%now%canom_load * isos%par%g * isos%domain%K ** 2.0), &
            maxval(isos%now%dz_ss), maxval(isos%now%mass_anom), maxval(isos%now%dwdt)
        return
    end subroutine nan_check

    subroutine isos_end(isos)

        implicit none 
        type(isos_class), intent(INOUT) :: isos 

        call deallocate_isos_state(isos%now)
        call deallocate_isos_state(isos%ref)
        call deallocate_isos_domain(isos%domain)
        call deallocate_isos_out(isos%out)
        call deallocate_isos_param(isos%par)

        return
    end subroutine isos_end

    subroutine isos_par_load(par, filename, group)

        use nml

        implicit none

        type(isos_param_class), intent(OUT) :: par
        character(len=*),       intent(IN)  :: filename 
        character(len=*),       intent(IN)  :: group 

        ! Physical constants
        call nml_read(filename,group,"E",               par%E)
        call nml_read(filename,group,"nu",              par%nu)
        call nml_read(filename,group,"rho_water",       par%rho_water)
        call nml_read(filename,group,"rho_ice",         par%rho_ice)
        call nml_read(filename,group,"rho_seawater",    par%rho_seawater)
        call nml_read(filename,group,"rho_uppermantle", par%rho_uppermantle)
        call nml_read(filename,group,"rho_litho",       par%rho_litho)
        call nml_read(filename,group,"g",               par%g)
        call nml_read(filename,group,"r_earth",         par%r_earth)
        call nml_read(filename,group,"m_earth",         par%m_earth)

        call nml_read(filename,group,"heterogeneous_ssh",   par%heterogeneous_ssh)
        call nml_read(filename,group,"interactive_sealevel",par%interactive_sealevel)
        call nml_read(filename,group,"include_elastic",     par%include_elastic)
        call nml_read(filename,group,"correct_distortion",  par%correct_distortion)
        call nml_read(filename,group,"correct_compression", par%correct_compression)
        call nml_read(filename,group,"include_V_af",    par%include_V_af)
        call nml_read(filename,group,"include_V_den",   par%include_V_den)
        call nml_read(filename,group,"include_V_pov",   par%include_V_pov)
        call nml_read(filename,group,"method",              par%method)
        call nml_read(filename,group,"dt_diagnostics",      par%dt_diagnostics)
        call nml_read(filename,group,"pad",                 par%min_pad)

        call nml_read(filename,group,"mantle",          par%mantle) 
        call nml_read(filename,group,"lithosphere",     par%lithosphere)
        call nml_read(filename,group,"layering",        par%layering)
        call nml_read(filename,group,"lumping",              par%lumping)
        call nml_read(filename,group,"viscosity_scaling_method", par%viscosity_scaling_method)
        call nml_read(filename,group,"viscosity_scaling", par%viscosity_scaling)

        call nml_read(filename,group,"nl",          par%nl)
        allocate(par%viscosities(par%nl))
        allocate(par%zl(par%nl))
        call nml_read(filename,group,"zl",          par%zl)
        call nml_read(filename,group,"viscosities",     par%viscosities)
        call nml_read(filename,group,"ref_viscosity",   par%eta_ref)
        call nml_read(filename,group,"tau",             par%tau)
        
        if (par%layering .eq. "parallel") then
            call nml_read(filename,group,"dl",          par%dl)
            par%dl = par%dl * 1e3_wp ! Convert to meters
        end if
        
        ! Convert to meters
        par%r_earth = par%r_earth * 1e3_wp
        par%min_pad = par%min_pad * 1e3_wp
        par%zl = par%zl * 1e3_wp

        if ((par%mantle .eq. "rheology_file") .or. &
            (par%lithosphere .eq. "rheology_file")) then
            call nml_read(filename, group, "rheology_file", par%rheology_file)
            call nml_read(filename, group, "litho_thickness_varname", &
                par%litho_thickness_varname)
            call nml_read(filename, group, "log10_viscosity_varname", &
                par%log10_viscosity_varname)
            call nml_read(filename, group, "stddev_log10_viscosity_varname", &
                par%stddev_log10_viscosity_varname)
            call nml_read(filename, group, "rheo_smoothing_radius", par%rheo_smoothing_radius)
            call nml_read(filename, group, "litho_thickness_scaling", par%litho_thickness_scaling)
            par%rheo_smoothing_radius = par%rheo_smoothing_radius * 1e3_wp ! Convert to meters
        end if

        call nml_read(filename, group, "mask_file",           par%mask_file)

        call nml_read(filename,group,"restart",         par%restart)
        if (trim(par%restart) .eq. "None" .or. &
            trim(par%restart) .eq. "none" .or. &
            trim(par%restart) .eq. "no") then 
            par%use_restart = .FALSE. 
        else 
            par%use_restart = .TRUE.
        end if

        call nml_read(filename,group,"dt_method", par%dt_method)
        call nml_read(filename,group,"atol",   par%atol)
        call nml_read(filename,group,"rtol",   par%rtol)
        call nml_read(filename,group,"dt_min", par%dt_min)
        call nml_read(filename,group,"dt_max", par%dt_max)
        call nml_read(filename,group,"dt_init", par%dt_init)
        call nml_read(filename,group,"q", par%q)

        return
    end subroutine isos_par_load

    subroutine allocate_isos(isos, nx_out, ny_out, nl)
        implicit none
        type(isos_class), intent(INOUT) :: isos
        integer, intent(IN)             :: nx_out, ny_out, nl

        ! First ensure arrays are not allocated
        call deallocate_isos_domain(isos%domain)
        call deallocate_isos_state(isos%now)
        call deallocate_isos_state(isos%ref)
        call deallocate_isos_out(isos%out)
        call deallocate_ode(isos%ode)

        call allocate_isos_domain(isos%domain, isos%domain%nx, isos%domain%ny, nl)
        call allocate_isos_state(isos%now, isos%domain%nx, isos%domain%ny)
        call allocate_isos_state(isos%ref, isos%domain%nx, isos%domain%ny)
        call allocate_isos_out(isos%out, nx_out, ny_out)
        call allocate_ode(isos%ode, isos%domain%nx, isos%domain%ny)

        return
    end subroutine allocate_isos

    subroutine deallocate_isos_param(par)
        implicit none
        type(isos_param_class), intent(INOUT) :: par

        ! First ensure arrays are not allocated
        if (allocated(par%viscosities)) deallocate(par%viscosities)
        if (allocated(par%zl))           deallocate(par%zl)

        return
    end subroutine deallocate_isos_param

    subroutine deallocate_isos_domain(domain)
        implicit none 
        type(isos_domain_class), intent(INOUT) :: domain

        if (allocated(domain%xc_ice))       deallocate(domain%xc_ice)
        if (allocated(domain%yc_ice))       deallocate(domain%yc_ice)
        if (allocated(domain%x_ice))        deallocate(domain%x_ice)
        if (allocated(domain%y_ice))        deallocate(domain%y_ice)
        if (allocated(domain%xc))           deallocate(domain%xc)
        if (allocated(domain%yc))           deallocate(domain%yc)
        if (allocated(domain%x))            deallocate(domain%x)
        if (allocated(domain%y))            deallocate(domain%y)

        if (allocated(domain%dx_matrix))    deallocate(domain%dx_matrix)
        if (allocated(domain%dy_matrix))    deallocate(domain%dy_matrix)
        if (allocated(domain%A))            deallocate(domain%A)
        if (allocated(domain%K))            deallocate(domain%K)
        if (allocated(domain%kappa))        deallocate(domain%kappa)
        if (allocated(domain%R))            deallocate(domain%R)
        if (allocated(domain%maskactive))   deallocate(domain%maskactive)

        if (allocated(domain%boundaries))   deallocate(domain%boundaries)
        if (allocated(domain%He_lith))      deallocate(domain%He_lith)
        if (allocated(domain%D_lith))       deallocate(domain%D_lith)
        if (allocated(domain%eta))          deallocate(domain%eta)
        if (allocated(domain%eta_eff))      deallocate(domain%eta_eff)
        if (allocated(domain%tau))          deallocate(domain%tau)

        if (allocated(domain%kei))          deallocate(domain%kei)
        if (allocated(domain%GV))           deallocate(domain%GV)
        if (allocated(domain%GE))           deallocate(domain%GE)
        if (allocated(domain%GN))           deallocate(domain%GN)

        if (allocated(domain%FGV))          deallocate(domain%FGV)
        if (allocated(domain%FGE))          deallocate(domain%FGE)
        if (allocated(domain%FGN))          deallocate(domain%FGN)
        return
    end subroutine deallocate_isos_domain

    subroutine deallocate_isos_state(state)
        implicit none 
        type(isos_state_class), intent(INOUT) :: state

        if (allocated(state%z_bed))             deallocate(state%z_bed)
        if (allocated(state%dwdt))              deallocate(state%dwdt)
        if (allocated(state%w))                 deallocate(state%w)
        if (allocated(state%w_equilibrium))     deallocate(state%w_equilibrium)
        if (allocated(state%we))                deallocate(state%we)

        if (allocated(state%Haf))               deallocate(state%Haf)
        if (allocated(state%Hice))              deallocate(state%Hice)

        if (allocated(state%z_ss))              deallocate(state%z_ss)
        if (allocated(state%dz_ss))             deallocate(state%dz_ss)
        if (allocated(state%canom_ice))         deallocate(state%canom_ice)
        if (allocated(state%canom_seawater))    deallocate(state%canom_seawater)
        if (allocated(state%canom_litho))       deallocate(state%canom_litho)
        if (allocated(state%canom_mantle))      deallocate(state%canom_mantle)
        if (allocated(state%canom_load))        deallocate(state%canom_load)
        if (allocated(state%canom_full))        deallocate(state%canom_full)
        if (allocated(state%mass_anom))         deallocate(state%mass_anom)

        if (allocated(state%maskocean))         deallocate(state%maskocean)
        if (allocated(state%maskgrounded))      deallocate(state%maskgrounded)
        if (allocated(state%maskcontinent))     deallocate(state%maskcontinent)

        return 
    end subroutine deallocate_isos_state

    subroutine deallocate_isos_out(out)
        implicit none 
        type(isos_out_class), intent(INOUT) :: out

        if (allocated(out%Hice))            deallocate(out%Hice)
        if (allocated(out%canom_full))      deallocate(out%canom_full)
        if (allocated(out%dwdt))            deallocate(out%dwdt)

        if (allocated(out%w))               deallocate(out%w)
        if (allocated(out%we))              deallocate(out%we)
        if (allocated(out%w_equilibrium))   deallocate(out%w_equilibrium)

        if (allocated(out%z_ss))            deallocate(out%z_ss)
        if (allocated(out%dz_ss))           deallocate(out%dz_ss)
        if (allocated(out%z_bed))           deallocate(out%z_bed)

        if (allocated(out%maskocean))       deallocate(out%maskocean)
        if (allocated(out%maskgrounded))    deallocate(out%maskgrounded)
        if (allocated(out%maskcontinent))   deallocate(out%maskcontinent)
        return
    end subroutine deallocate_isos_out

    subroutine deallocate_ode(ode)
        implicit none
        type(ode_class), intent(INOUT) :: ode

        if (allocated(ode%x))  deallocate(ode%x)
        if (allocated(ode%x1)) deallocate(ode%x1)
        if (allocated(ode%x2)) deallocate(ode%x2)

        if (allocated(ode%k1)) deallocate(ode%k1)
        if (allocated(ode%k2)) deallocate(ode%k2)
        if (allocated(ode%k3)) deallocate(ode%k3)
        if (allocated(ode%k4)) deallocate(ode%k4)
        if (allocated(ode%k5)) deallocate(ode%k5)
        if (allocated(ode%k6)) deallocate(ode%k6)

        if (allocated(ode%y1)) deallocate(ode%y1)
        if (allocated(ode%y2)) deallocate(ode%y2)
        if (allocated(ode%y3)) deallocate(ode%y3)
        if (allocated(ode%y4)) deallocate(ode%y4)
        if (allocated(ode%y5)) deallocate(ode%y5)
        if (allocated(ode%y6)) deallocate(ode%y6)

        return
    end subroutine deallocate_ode

    subroutine allocate_isos_domain(domain, nx, ny, nl)
        implicit none
        integer, intent(IN) :: nx, ny, nl
        type(isos_domain_class), intent(INOUT) :: domain

        allocate(domain%xc_ice(domain%nx_ice))
        allocate(domain%yc_ice(domain%ny_ice))
        allocate(domain%x_ice(domain%nx_ice, domain%ny_ice))
        allocate(domain%y_ice(domain%nx_ice, domain%ny_ice))

        allocate(domain%xc(nx))
        allocate(domain%yc(ny))
        allocate(domain%x(nx, ny))
        allocate(domain%y(nx, ny))

        allocate(domain%dx_matrix(nx, ny))
        allocate(domain%dy_matrix(nx, ny))
        allocate(domain%A(nx, ny))
        allocate(domain%K(nx, ny))
        allocate(domain%kappa(nx, ny))
        allocate(domain%R(nx, ny))
        allocate(domain%maskactive(nx, ny))

        allocate(domain%He_lith(nx, ny))
        allocate(domain%D_lith(nx, ny))
        allocate(domain%eta_eff(nx, ny))
        allocate(domain%tau(nx, ny))
        allocate(domain%eta(nx, ny, nl))
        allocate(domain%boundaries(nx, ny, nl))

        allocate(domain%kei(nx, ny))
        allocate(domain%GV(nx, ny))
        allocate(domain%GE(nx, ny))
        allocate(domain%GN(nx, ny))

        allocate(domain%FGV(2*nx-1, 2*ny-1))
        allocate(domain%FGE(2*nx-1, 2*ny-1))
        allocate(domain%FGN(2*nx-1, 2*ny-1))

        ! Set some values to zero for safety

        domain%kei = 0.0 
        domain%GV  = 0.0
        domain%GE  = 0.0
        domain%GN  = 0.0
        
        domain%tau = 0.0 

        return
    end subroutine allocate_isos_domain

    subroutine allocate_isos_state(state, nx, ny)
        implicit none
        integer, intent(IN) :: nx
        integer, intent(IN) :: ny
        type(isos_state_class), intent(INOUT) :: state

        allocate(state%z_bed(nx, ny))
        allocate(state%dwdt(nx, ny))
        allocate(state%w(nx, ny))
        allocate(state%w_equilibrium(nx, ny))
        allocate(state%we(nx, ny))

        allocate(state%Haf(nx, ny))
        allocate(state%Hice(nx, ny))

        allocate(state%z_ss(nx, ny))
        allocate(state%dz_ss(nx, ny))
        allocate(state%canom_ice(nx, ny))
        allocate(state%canom_seawater(nx, ny))
        allocate(state%canom_litho(nx, ny))
        allocate(state%canom_mantle(nx, ny))
        allocate(state%canom_load(nx, ny))
        allocate(state%canom_full(nx, ny))
        allocate(state%mass_anom(nx, ny))

        allocate(state%maskocean(nx, ny))
        allocate(state%maskgrounded(nx, ny))
        allocate(state%maskcontinent(nx, ny))

        return
    end subroutine allocate_isos_state

    subroutine allocate_isos_out(out, nx, ny)
        implicit none 
        type(isos_out_class), intent(INOUT) :: out
        integer, intent(IN) :: nx, ny

        allocate(out%Hice(nx, ny))
        allocate(out%canom_full(nx, ny))
        allocate(out%dwdt(nx, ny))

        allocate(out%w(nx, ny))
        allocate(out%we(nx, ny))
        allocate(out%w_equilibrium(nx, ny))

        allocate(out%z_ss(nx, ny))
        allocate(out%dz_ss(nx, ny))
        allocate(out%z_bed(nx, ny))

        allocate(out%maskocean(nx, ny))
        allocate(out%maskgrounded(nx, ny))
        allocate(out%maskcontinent(nx, ny))
        return
    end subroutine allocate_isos_out

    subroutine allocate_ode(ode, nx, ny)
        implicit none
        type(ode_class), intent(INOUT) :: ode
        integer, intent(IN) :: nx, ny

        allocate(ode%x(nx, ny))
        allocate(ode%x1(nx, ny))
        allocate(ode%x2(nx, ny))

        allocate(ode%k1(nx, ny))
        allocate(ode%k2(nx, ny))
        allocate(ode%k3(nx, ny))
        allocate(ode%k4(nx, ny))
        allocate(ode%k5(nx, ny))
        allocate(ode%k6(nx, ny))

        allocate(ode%y1(nx, ny))
        allocate(ode%y2(nx, ny))
        allocate(ode%y3(nx, ny))
        allocate(ode%y4(nx, ny))
        allocate(ode%y5(nx, ny))
        allocate(ode%y6(nx, ny))

        return
    end subroutine allocate_ode

    subroutine nc_read_and_scale_vec(fname, varname, vals)

        implicit none
        character(len=*), intent(IN) :: fname, varname
        real(wp), intent(OUT) :: vals(:)
        character(len=256) :: string_buffer

        call nc_read(fname, varname, vals)
        call nc_read_attr(fname, varname, "units", string_buffer)
        if (string_buffer .eq. "km") then
            vals = vals * 1e3_wp ! convert to meters
        else if (string_buffer .eq. "m") then
            write(*,*) "nc_read_and_scale_vec:: units are already in meters."
            vals = vals
        else
            write(*,*) "nc_read_and_scale_vec:: unknown unit."
            stop
        end if
    end subroutine nc_read_and_scale_vec

    subroutine nc_read_and_scale_matrix(fname, varname, vals)

        implicit none
        character(len=*), intent(IN) :: fname, varname
        real(wp), intent(OUT) :: vals(:, :)
        character(len=256) :: string_buffer

        call nc_read(fname, varname, vals)
        call nc_read_attr(fname, varname, "units", string_buffer)
        if (string_buffer .eq. "km") then
            vals = vals * 1e3_wp ! convert to meters
        else if (string_buffer .eq. "m") then
            write(*,*) "nc_read_and_scale_matrix:: units are already in meters."
            vals = vals
        else
            write(*,*) "nc_read_and_scale_matrix:: unknown unit."
            stop
        end if
    end subroutine nc_read_and_scale_matrix

end module fastisostasy