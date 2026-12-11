module sealevel

    use isostasy_defs, only : wp, isos_class, isos_state_class, isos_domain_class, isos_param_class
    use isos_utils

    implicit none

    public :: sea_surface
    public :: calc_z_ss
    public :: calc_columnanoms_ice
    public :: calc_columnanoms_seawater
    public :: calc_columnanoms_lithosphere
    public :: calc_columnanoms_mantle
    public :: calc_columnanoms_load
    public :: calc_columnanoms_full
    public :: calc_mass_anom
    public :: height_above_floatation
    public :: calc_Haf
    public :: calc_masks
    public :: calc_maskcontinent
    public :: cal_maskgrounded
    public :: calc_maskocean
    public :: calc_sl_contributions
    public :: seed_sl_contributions

    contains

    ! Sea-surface height from the barystatic sea level and the total sea-surface
    ! perturbation. This is the single definition of z_ss, used for both the
    ! reference and the current state: z_ss is a diagnostic, never built on top
    ! of another z_ss (which would count the reference bsl twice).
    elemental function sea_surface(bsl, dz_ss) result(z_ss)
        implicit none
        real(wp), intent(IN) :: bsl
        real(wp), intent(IN) :: dz_ss
        real(wp)             :: z_ss

        z_ss = bsl + dz_ss
    end function sea_surface

    subroutine calc_z_ss(state)
        implicit none
        type(isos_state_class), intent(INOUT) :: state

        state%z_ss = sea_surface(state%bsl, state%dz_ss)
        return
    end subroutine calc_z_ss

    subroutine calc_columnanoms_load(isos)
        implicit none
        type(isos_class), intent(INOUT)     :: isos 

        isos%now%canom_load = isos%now%canom_ice

        if (isos%par%interactive_sealevel) then
            isos%now%canom_load = isos%now%canom_load + isos%now%canom_seawater
        end if

        call maskfield(isos%now%canom_load, isos%now%canom_load, isos%domain%maskactive, &
            isos%domain%nx, isos%domain%ny)
    end subroutine calc_columnanoms_load

    ! Calculate the column anomalies of the solid Earth.
    subroutine calc_columnanoms_full(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        isos%now%canom_full = isos%now%canom_load
        isos%now%canom_full = isos%now%canom_full + isos%now%canom_litho + isos%now%canom_mantle
        call maskfield(isos%now%canom_full, isos%now%canom_full, isos%domain%maskactive, &
            isos%domain%nx, isos%domain%ny)
        return
    end subroutine calc_columnanoms_full

    subroutine calc_columnanoms_ice(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        isos%now%canom_ice = 0.0_wp
        call add_columnanom(isos%par%rho_ice, isos%now%Haf, isos%ref%Haf, isos%now%canom_ice)
    end subroutine calc_columnanoms_ice

    subroutine calc_columnanoms_seawater(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        isos%now%canom_seawater = 0.0_wp
        call add_columnanom(isos%par%rho_water, isos%now%z_ss, isos%ref%z_ss, &
            isos%now%canom_seawater, isos%now%maskocean)
    end subroutine calc_columnanoms_seawater

    subroutine calc_columnanoms_lithosphere(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        isos%now%canom_litho = 0.0_wp
        call add_columnanom(isos%par%rho_litho, isos%now%we, isos%ref%we, isos%now%canom_litho)
    end subroutine calc_columnanoms_lithosphere

    subroutine calc_columnanoms_mantle(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        isos%now%canom_mantle = 0.0_wp
        call add_columnanom(isos%par%rho_uppermantle, isos%now%w, isos%ref%w, &
            isos%now%canom_mantle)
    end subroutine calc_columnanoms_mantle

    !
    subroutine add_columnanom(rho, H_now, H_ref, canom, mask)
        implicit none

        real(wp), intent(IN)    :: rho
        real(wp), intent(IN)    :: H_now(:, :)
        real(wp), intent(IN)    :: H_ref(:, :)
        real(wp), intent(INOUT) :: canom(:, :)
        logical, intent(INOUT), optional  :: mask(:, :)

        integer                 :: nx, ny
        real(wp), allocatable   :: canom_helper(:, :)

        if (present(mask)) then
            nx = size(canom, 1)
            ny = size(canom, 2)
            allocate(canom_helper(nx, ny))
            canom_helper = 0.0_wp

            call maskfield(canom_helper, rho * (H_now - H_ref), mask, nx, ny)
            canom = canom + canom_helper
        else
            canom = canom + rho * (H_now - H_ref)
        end if
        return
    end subroutine add_columnanom

    subroutine calc_mass_anom(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos 

        call maskfield(isos%now%mass_anom, isos%domain%A * isos%now%canom_full, &
            isos%domain%maskactive, isos%domain%nx, isos%domain%ny)
        return
    end subroutine calc_mass_anom

    ! Ice thickness above floatation for a given sea-surface height.
    elemental function height_above_floatation(Hice, z_bed, z_ss, rho_ice, rho_seawater) &
        result(Haf)
        implicit none
        real(wp), intent(IN) :: Hice, z_bed, z_ss, rho_ice, rho_seawater
        real(wp)             :: Haf
        real(wp)             :: H_float

        ! Ice thickness needed to float in the local water column (>= 0)
        H_float = max((z_ss - z_bed) * (rho_seawater / rho_ice), 0.0_wp)
        Haf = max(Hice - H_float, 0.0_wp)
    end function height_above_floatation

    subroutine calc_Haf(state, par)
        implicit none
        type(isos_state_class), intent(INOUT) :: state
        type(isos_param_class), intent(IN)    :: par

        state%Haf = height_above_floatation(state%Hice, state%z_bed, state%z_ss, &
            par%rho_ice, par%rho_seawater)
    end subroutine calc_Haf

    subroutine calc_masks(state)
        implicit none
        type(isos_state_class), intent(INOUT)   :: state

        call calc_maskcontinent(state)
        call cal_maskgrounded(state)
        call calc_maskocean(state)
        return
    end subroutine calc_masks

    subroutine calc_maskcontinent(state)
        implicit none
        type(isos_state_class), intent(INOUT)   :: state
        state%maskcontinent = state%z_bed > state%z_ss
    end subroutine calc_maskcontinent

    subroutine cal_maskgrounded(state)
        implicit none
        type(isos_state_class), intent(INOUT)   :: state
        state%maskgrounded = (state%Hice > 0.0_wp) .and. (state%Haf > 0.0_wp)
    end subroutine cal_maskgrounded

    subroutine calc_maskocean(state)
        implicit none
        
        type(isos_state_class), intent(INOUT)   :: state
        integer                         :: i, j, nx, ny
        nx = size(state%maskocean, 1)
        ny = size(state%maskocean, 2)

        do i = 1, nx
        do j = 1, ny
            if (state%maskcontinent(i, j) .or. state%maskgrounded(i, j)) then
                state%maskocean(i, j) = .false.
            else
                state%maskocean(i, j) = .true.
            endif
        end do
        end do

    end subroutine calc_maskocean

    ! Volume contributions to the barystatic sea level following Goelzer et al. (2020),
    ! each switched on/off by par%include_V_*, and their change since the last call.
    ! All terms are anomalies with respect to the reference state, summed over the
    ! active domain.
    !
    ! The terms are evaluated on the sea surface with bsl held at its reference
    ! value (z_ss_fix). deltaV_bsl thus reflects changes of ice, bedrock and dz_ss
    ! only, and not the bsl change it drives itself: the bsl rise over the domain's
    ! ocean is already accounted for by A_ocean, and including it here would feed
    ! the bsl change back into deltaV_bsl.
    subroutine calc_sl_contributions(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos
        real(wp)                          :: V_old
        real(wp), allocatable             :: z_ss_fix(:, :)

        V_old = isos%now%V_af + isos%now%V_den + isos%now%V_pov

        allocate(z_ss_fix(isos%domain%nx, isos%domain%ny))
        z_ss_fix = sea_surface(isos%ref%bsl, isos%now%dz_ss)

        call calc_V_af(isos, z_ss_fix)
        call calc_V_den(isos)
        call calc_V_pov(isos, z_ss_fix)

        isos%now%deltaV_bsl = (isos%now%V_af + isos%now%V_den + isos%now%V_pov) - V_old

        return
    end subroutine calc_sl_contributions

    ! Set the volume contributions of the current state as the baseline V_old
    ! without producing a change (deltaV_bsl = 0), e.g. on a cold start.
    subroutine seed_sl_contributions(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        call calc_sl_contributions(isos)
        isos%now%deltaV_bsl = 0.0_wp

        return
    end subroutine seed_sl_contributions

    ! Ice above floatation, Goelzer et al. (2020), eq. 13 (in seawater volume).
    subroutine calc_V_af(isos, z_ss_fix)
        implicit none
        type(isos_class), intent(INOUT)   :: isos
        real(wp),         intent(IN)      :: z_ss_fix(:, :)

        if (.not. isos%par%include_V_af) then
            isos%now%V_af = 0.0_wp
            return
        end if

        isos%now%V_af = sum( (height_above_floatation(isos%now%Hice, isos%now%z_bed, &
            z_ss_fix, isos%par%rho_ice, isos%par%rho_seawater) - isos%ref%Haf) * &
            isos%domain%A, mask=isos%domain%maskactive ) * &
            (isos%par%rho_ice / isos%par%rho_seawater)
    end subroutine calc_V_af

    ! Density difference between meltwater and seawater, Goelzer et al. (2020), eq. 10.
    subroutine calc_V_den(isos)
        implicit none
        type(isos_class), intent(INOUT)   :: isos

        if (.not. isos%par%include_V_den) then
            isos%now%V_den = 0.0_wp
            return
        end if

        isos%now%V_den = sum( (isos%now%Hice - isos%ref%Hice) * isos%domain%A, &
            mask=isos%domain%maskactive ) * isos%par%Vden_factor
    end subroutine calc_V_den

    ! Potential ocean volume, Goelzer et al. (2020), eq. 14. Only the active domain is
    ! counted: the far-field compensation of the bedrock displacement is neglected.
    subroutine calc_V_pov(isos, z_ss_fix)
        implicit none
        type(isos_class), intent(INOUT)   :: isos
        real(wp),         intent(IN)      :: z_ss_fix(:, :)

        if (.not. isos%par%include_V_pov) then
            isos%now%V_pov = 0.0_wp
            return
        end if

        isos%now%V_pov = sum( (max(z_ss_fix - isos%now%z_bed, 0.0_wp) - &
            max(isos%ref%z_ss - isos%ref%z_bed, 0.0_wp)) * isos%domain%A, &
            mask=isos%domain%maskactive )
    end subroutine calc_V_pov

end module sealevel