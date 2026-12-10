program test_sealevel_bsl
    ! Consistency checks for the sea-surface height z_ss and the barystatic sea level.
    !
    ! Cases A-C: no ice and no gravitational perturbation (dz_ss = 0), so z_ss must
    ! equal bsl everywhere. Half of the domain has z_bed = -150 m: with bsl = -120 m
    ! it must be ocean. A double-counted bsl (z_ss = -240 m) turns it into continent.
    !   A: cold start with bsl /= 0, reference set from the initial state
    !   B: cold start with bsl = 0, then bsl changes (as with method="fastiso")
    !   C: reference set externally without bsl (the yelmox path), cold start at bsl /= 0
    ! Case D: restart continuity at bsl /= 0 with a thinning marine ice disk: z_ss,
    !   Haf, z_bed and the masks must be identical after writing and reading a restart.
    ! Case E: no bsl feedback. With all volume terms on and ice and bed fixed, a bsl
    !   change must not produce any deltaV_bsl.
    ! Case F: switches include_V_af/den/pov. A grounded ice disk thins by 100 m with
    !   fixed bed: each term alone must match its analytic value, off terms must be
    !   zero, and all terms together must give their sum.
    ! Case G: no init jump. Cold start with ice differing from the reference ice and
    !   heterogeneous ssh: bsl must not change during initialisation and dz_ss must be
    !   computed at init. With constant ice, bsl may then only change by the settling
    !   of the dz_ss <-> Haf coupling (dz_ss at init is computed from Haf without
    !   dz_ss; ~1e-5 m here), far below the former jump (~0.1 m here).
    !
    ! method = 0 in the namelist: no vertical displacement, so z_bed stays fixed.
    !
    ! Run from the FastIsostasy root directory (reads par/test_isostasy_test1a.nml).

    use isostasy_defs, only : wp
    use fastisostasy
    use barysealevel
    use sealevel, only : height_above_floatation

    implicit none

    character(len=*), parameter :: path_par = "par/test_isostasy_test1a.nml"
    character(len=*), parameter :: file_restart = "output/test_sealevel_bsl_restart.nc"
    integer,  parameter :: nx = 32, ny = 32
    real(wp), parameter :: dx = 32.e3_wp
    real(wp), parameter :: bsl_target = -120.0_wp
    real(wp), parameter :: tol = 1.e-6_wp
    integer :: nfail

    nfail = 0
    call run_case("A: cold start at bsl=-120", bsl_target, bsl_target, .false., nfail)
    call run_case("B: cold start at bsl=0, then bsl=-120", 0.0_wp, bsl_target, .false., nfail)
    call run_case("C: external ref (yelmox path), cold start at bsl=-120", &
        bsl_target, bsl_target, .true., nfail)
    call restart_case("D: restart continuity at bsl=-5", nfail)
    call feedback_case("E: no bsl feedback (fixed ice and bed, bsl 0 -> -10)", nfail)
    call switches_case("F: switches include_V_af/den/pov (ice thins by 100 m)", nfail)
    call init_jump_case("G: no init jump (cold start with H = 0.9*H_ref, ssh on)", nfail)

    write(*,*)
    if (nfail == 0) then
        write(*,*) "test_sealevel_bsl: ALL CHECKS PASSED"
    else
        write(*,*) "test_sealevel_bsl: FAILED CHECKS = ", nfail
        error stop 1
    end if

contains

    subroutine init_bsl(bsl, method, bsl_value)
        ! Minimal bsl object, set by hand (no namelist needed)
        type(bsl_class),  intent(INOUT) :: bsl
        character(len=*), intent(IN)    :: method
        real(wp),         intent(IN)    :: bsl_value

        bsl%method = method
        bsl%constant_ocean_surface = .true.
        bsl%A_ocean_pd  = 3.625e14_wp
        bsl%A_ocean_now = bsl%A_ocean_pd
        bsl%bsl_init = bsl_value
        bsl%bsl_now  = bsl_value
    end subroutine init_bsl

    subroutine run_case(label, bsl_start, bsl_later, external_ref, nfail)
        character(len=*), intent(IN)    :: label
        real(wp),         intent(IN)    :: bsl_start, bsl_later
        logical,          intent(IN)    :: external_ref
        integer,          intent(INOUT) :: nfail

        type(isos_class) :: isos
        type(bsl_class)  :: bsl
        real(wp) :: z_bed(nx, ny), H_ice(nx, ny)
        integer  :: n, n_ocean_expected

        z_bed = -1000.0_wp
        z_bed(:, ny/2+1:) = -150.0_wp
        H_ice = 0.0_wp
        n_ocean_expected = nx * ny      ! everything below -120 m

        call init_bsl(bsl, "const", bsl_start)

        write(*,*)
        write(*,*) "=== ", label, " ==="
        call isos_init(isos, path_par, "isostasy", nx, ny, dx, dx)
        if (external_ref) call isos_init_ref(isos, z_bed, H_ice)
        call isos_init_state(isos, z_bed, H_ice, 0.0_wp, bsl)

        call check_ssh(isos, "after isos_init_state", bsl_start, n_ocean_expected, nfail)

        bsl%bsl_init = bsl_later
        bsl%bsl_now  = bsl_later
        do n = 1, 3
            call isos_update(isos, H_ice, real(10*n, wp), bsl)
        end do
        call check_ssh(isos, "after 3x isos_update", bsl_later, n_ocean_expected, nfail)

        call isos_end(isos)
    end subroutine run_case

    subroutine check_ssh(isos, stage, bsl_expected, n_ocean_expected, nfail)
        type(isos_class), intent(IN)    :: isos
        character(len=*), intent(IN)    :: stage
        real(wp),         intent(IN)    :: bsl_expected
        integer,          intent(IN)    :: n_ocean_expected
        integer,          intent(INOUT) :: nfail
        real(wp) :: err
        integer  :: n_ocean

        err = maxval(abs(isos%now%z_ss - bsl_expected), mask=isos%domain%maskactive)
        n_ocean = count(isos%now%maskocean .and. isos%domain%maskactive)

        write(*,'(a,a)')          "  ", stage
        write(*,'(a,2f10.3)')     "    ref%bsl, now%bsl      = ", isos%ref%bsl, isos%now%bsl
        write(*,'(a,2f10.3)')     "    ref%z_ss  min/max     = ", minval(isos%ref%z_ss), maxval(isos%ref%z_ss)
        write(*,'(a,2f10.3)')     "    now%z_ss  min/max     = ", minval(isos%now%z_ss), maxval(isos%now%z_ss)
        write(*,'(a,f10.3)')      "    expected z_ss         = ", bsl_expected
        write(*,'(a,i6,a,i6)')    "    ocean cells           = ", n_ocean, " expected ", n_ocean_expected
        call verdict((err < tol) .and. (n_ocean == n_ocean_expected), &
            "max |z_ss - bsl| = ", err, nfail)
    end subroutine check_ssh

    subroutine restart_case(label, nfail)
        character(len=*), intent(IN)    :: label
        integer,          intent(INOUT) :: nfail

        type(isos_class) :: isos1, isos2
        type(bsl_class)  :: bsl
        real(wp) :: z_bed(nx, ny), H0(nx, ny), H_ice(nx, ny), t, err
        integer  :: n, n_mask_diff

        ! The disk thins over time, giving grounded, floating and open-ocean cells.
        call marine_disk(z_bed, H0)
        call init_bsl(bsl, "const", -5.0_wp)

        write(*,*)
        write(*,*) "=== ", label, " ==="
        call isos_init(isos1, path_par, "isostasy", nx, ny, dx, dx)
        call isos_init_ref(isos1, z_bed, H0)
        call isos_init_state(isos1, z_bed, H0, 0.0_wp, bsl)

        H_ice = H0
        do n = 1, 20
            t = 10.0_wp * n
            H_ice = H0 * (1.0_wp - t / 400.0_wp)
            call isos_update(isos1, H_ice, t, bsl)
        end do
        call isos_restart_write(isos1, file_restart, t)

        ! Restart a fresh instance from the file at the same time
        call isos_init(isos2, path_par, "isostasy", nx, ny, dx, dx)
        isos2%par%restart     = file_restart
        isos2%par%use_restart = .true.
        call isos_init_state(isos2, z_bed, H_ice, t, bsl)

        err = max(maxval(abs(isos2%now%z_ss  - isos1%now%z_ss)),  &
                  maxval(abs(isos2%now%Haf   - isos1%now%Haf)),   &
                  maxval(abs(isos2%now%z_bed - isos1%now%z_bed)))
        n_mask_diff = count(isos2%now%maskocean    .neqv. isos1%now%maskocean) + &
                      count(isos2%now%maskgrounded .neqv. isos1%now%maskgrounded)

        write(*,'(a,2f10.3)')  "    now%bsl before/after  = ", isos1%now%bsl, isos2%now%bsl
        write(*,'(a,2f10.3)')  "    min z_ss before/after = ", minval(isos1%now%z_ss), minval(isos2%now%z_ss)
        write(*,'(a,2es12.4)') "    sum Haf before/after  = ", sum(isos1%now%Haf), sum(isos2%now%Haf)
        write(*,'(a,3i6)')     "    grounded/floating/ocean cells = ", count(isos1%now%maskgrounded), &
            count(H_ice > 0.0_wp .and. .not. isos1%now%maskgrounded), count(isos1%now%maskocean)
        write(*,'(a,i6)')      "    differing mask cells  = ", n_mask_diff
        call verdict((err < tol) .and. (n_mask_diff == 0), "max field difference = ", err, nfail)

        call isos_end(isos1)
        call isos_end(isos2)
    end subroutine restart_case

    subroutine marine_disk(z_bed, H0)
        ! Bed sloping from +200 m at the centre to -1300 m at the corners; 1500 m ice
        ! disk of radius 300 km, grounded everywhere (also where the bed is marine).
        real(wp), intent(OUT) :: z_bed(nx, ny), H0(nx, ny)
        real(wp) :: r
        integer  :: i, j

        do i = 1, nx
        do j = 1, ny
            r = dx * sqrt(real(i - nx/2, wp)**2 + real(j - ny/2, wp)**2)
            z_bed(i, j) = 200.0_wp - 3.e-3_wp * r
            H0(i, j) = 0.0_wp
            if (r < 300.e3_wp) H0(i, j) = 1500.0_wp
        end do
        end do
    end subroutine marine_disk

    subroutine feedback_case(label, nfail)
        character(len=*), intent(IN)    :: label
        integer,          intent(INOUT) :: nfail

        type(isos_class) :: isos
        type(bsl_class)  :: bsl
        real(wp) :: z_bed(nx, ny), H0(nx, ny), dV_moving

        call marine_disk(z_bed, H0)
        call init_bsl(bsl, "const", 0.0_wp)

        write(*,*)
        write(*,*) "=== ", label, " ==="
        call isos_init(isos, path_par, "isostasy", nx, ny, dx, dx)
        isos%par%include_V_af  = .true.
        isos%par%include_V_den = .true.
        isos%par%include_V_pov = .true.
        call isos_init_ref(isos, z_bed, H0)
        call isos_init_state(isos, z_bed, H0, 0.0_wp, bsl)

        bsl%bsl_init = -10.0_wp
        bsl%bsl_now  = -10.0_wp
        call isos_update(isos, H0, 10.0_wp, bsl)

        ! For information: deltaV if the terms were evaluated on the actual sea
        ! surface (moving bsl), as before.
        dV_moving = sum( (height_above_floatation(isos%now%Hice, isos%now%z_bed, &
            isos%now%z_ss, isos%par%rho_ice, isos%par%rho_seawater) - isos%ref%Haf) * &
            isos%domain%A ) * isos%par%rho_ice / isos%par%rho_seawater + &
            sum( (max(isos%now%z_ss - isos%now%z_bed, 0.0_wp) - &
            max(isos%ref%z_ss - isos%ref%z_bed, 0.0_wp)) * isos%domain%A )

        write(*,'(a,es12.4,a)') "    deltaV_bsl            = ", isos%now%deltaV_bsl, " m^3"
        write(*,'(a,es12.4,a,f8.4,a)') "    with moving bsl would be ", dV_moving, &
            " m^3 (", -dV_moving / bsl%A_ocean_now, " m of bsl)"
        call verdict(abs(isos%now%deltaV_bsl) < 1.0_wp, "|deltaV_bsl| = ", &
            abs(isos%now%deltaV_bsl), nfail)

        call isos_end(isos)
    end subroutine feedback_case

    subroutine switches_case(label, nfail)
        character(len=*), intent(IN)    :: label
        integer,          intent(INOUT) :: nfail

        real(wp) :: dV(4), V(3, 4), dV_expected(4), A_disk, Vden_factor, rho_ratio
        logical  :: sw(3, 4), ok
        integer  :: k
        character(len=8), parameter :: names(4) = ["af only ", "den only", "pov only", "all     "]

        sw(:, 1) = [.true.,  .false., .false.]
        sw(:, 2) = [.false., .true.,  .false.]
        sw(:, 3) = [.false., .false., .true. ]
        sw(:, 4) = [.true.,  .true.,  .true. ]

        write(*,*)
        write(*,*) "=== ", label, " ==="
        do k = 1, 4
            call thin_disk(sw(:, k), dV(k), V(:, k), A_disk, Vden_factor, rho_ratio)
        end do

        ! The disk stays grounded (H = 1400 m > floatation thickness <= 790 m), so
        ! Haf drops by exactly 100 m in every ice cell.
        dV_expected(1) = -100.0_wp * A_disk * rho_ratio
        dV_expected(2) = -100.0_wp * A_disk * Vden_factor
        dV_expected(3) = 0.0_wp
        dV_expected(4) = sum(dV_expected(1:3))

        ok = .true.
        do k = 1, 4
            write(*,'(a,a,a,es14.6,a,es14.6)') "    ", names(k), ": deltaV = ", dV(k), &
                "  expected ", dV_expected(k)
            ok = ok .and. abs(dV(k) - dV_expected(k)) <= 1.e-5_wp * abs(dV_expected(1))
            ! Switched-off terms must be exactly zero
            ok = ok .and. all(merge(0.0_wp, V(:, k), sw(:, k)) == 0.0_wp)
        end do
        call verdict(ok, "max |deltaV - expected| = ", maxval(abs(dV - dV_expected)), nfail)
    end subroutine switches_case

    subroutine thin_disk(switches, dV, V, A_disk, Vden_factor, rho_ratio)
        logical,  intent(IN)  :: switches(3)
        real(wp), intent(OUT) :: dV, V(3), A_disk, Vden_factor, rho_ratio

        type(isos_class) :: isos
        type(bsl_class)  :: bsl
        real(wp) :: z_bed(nx, ny), H0(nx, ny)

        call marine_disk(z_bed, H0)
        call init_bsl(bsl, "const", 0.0_wp)

        call isos_init(isos, path_par, "isostasy", nx, ny, dx, dx)
        isos%par%include_V_af  = switches(1)
        isos%par%include_V_den = switches(2)
        isos%par%include_V_pov = switches(3)
        call isos_init_ref(isos, z_bed, H0)
        call isos_init_state(isos, z_bed, H0, 0.0_wp, bsl)
        call isos_update(isos, H0 - merge(100.0_wp, 0.0_wp, H0 > 0.0_wp), 10.0_wp, bsl)

        dV = isos%now%deltaV_bsl
        V  = [isos%now%V_af, isos%now%V_den, isos%now%V_pov]
        A_disk = sum(isos%domain%A, mask=H0 > 0.0_wp)
        Vden_factor = isos%par%Vden_factor
        rho_ratio = isos%par%rho_ice / isos%par%rho_seawater

        call isos_end(isos)
    end subroutine thin_disk

    subroutine init_jump_case(label, nfail)
        character(len=*), intent(IN)    :: label
        integer,          intent(INOUT) :: nfail

        type(isos_class) :: isos
        type(bsl_class)  :: bsl
        real(wp) :: z_bed(nx, ny), H0(nx, ny), bsl_after_init, dz_ss_init, settling
        integer  :: n
        real(wp), parameter :: tol_settling = 1.e-4_wp   ! [m]

        call marine_disk(z_bed, H0)
        call init_bsl(bsl, "fastiso", 0.0_wp)

        write(*,*)
        write(*,*) "=== ", label, " ==="
        call isos_init(isos, path_par, "isostasy", nx, ny, dx, dx)
        isos%par%include_V_af  = .true.
        isos%par%include_V_den = .true.
        isos%par%include_V_pov = .true.
        isos%par%heterogeneous_ssh = .true.
        call isos_init_ref(isos, z_bed, H0)
        call isos_init_state(isos, z_bed, 0.9_wp * H0, 0.0_wp, bsl)
        bsl_after_init = bsl%bsl_now
        dz_ss_init = maxval(abs(isos%now%dz_ss))

        do n = 1, 3
            call isos_update(isos, 0.9_wp * H0, 10.0_wp * n, bsl)
        end do
        settling = abs(bsl%bsl_now - bsl_after_init)

        write(*,'(a,es12.4,a)') "    bsl after init        = ", bsl_after_init, "  (must be 0)"
        write(*,'(a,es12.4)')   "    bsl after 3 steps     = ", bsl%bsl_now
        write(*,'(a,es12.4)')   "    max |dz_ss| at init   = ", dz_ss_init
        call verdict((bsl_after_init == 0.0_wp) .and. (dz_ss_init > 0.0_wp) .and. &
            (settling < tol_settling), "bsl after init / settling = ", &
            max(abs(bsl_after_init), settling), nfail)

        call isos_end(isos)
    end subroutine init_jump_case

    subroutine verdict(ok, what, err, nfail)
        logical,          intent(IN)    :: ok
        character(len=*), intent(IN)    :: what
        real(wp),         intent(IN)    :: err
        integer,          intent(INOUT) :: nfail

        if (ok) then
            write(*,'(a)') "    -> PASS"
        else
            write(*,'(a,a,es10.3)') "    -> FAIL, ", what, err
            nfail = nfail + 1
        end if
    end subroutine verdict

end program test_sealevel_bsl
