program test_fortnum_special_toroidal_split_jet
    ! Second and third x derivatives of the logarithmic split Q = L p + r.
    ! Oracles: mpmath legenp/legenq (type=3, 90 digits, derivatives by
    ! mpmath.diff with step 1e-28) at x - 1 from 1e-12 to 2; agreement of the
    ! Taylor series and the Legendre-equation formulas across their switch;
    ! orders 0 and 1 equal to toroidal_q_log_split.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
    use fortnum_special_toroidal, only: toroidal_q_log_split, &
        toroidal_q_log_split_jet
    implicit none

    integer, parameter :: nmax = 10
    real(dp), parameter :: x_ref(6) = [1.000000000001_dp, 1.000001_dp, &
        1.001_dp, 1.05_dp, 1.5_dp, 3.0_dp]
    integer, parameter :: n_ref(5) = [0, 1, 2, 5, 10]
    real(dp), parameter :: p2_ref(5, 6) = reshape([ &
        0.070312499999926757813_dp, &
        -0.11718749999989746094_dp, &
        0.82031249999969238281_dp, &
        70.382812500219946289_dp, &
        1218.8203125190440674_dp, &
        0.070312426757868576012_dp, &
        -0.11718739746100959773_dp, &
        0.82031219238297111503_dp, &
        70.383032446464332227_dp, &
        1218.8393566718278972_dp, &
        0.070239313850722310906_dp, &
        -0.11708503298904375398_dp, &
        0.82000504134174274546_dp, &
        70.602934086509597848_dp, &
        1237.9691027427690651_dp, &
        0.066785994050570410784_dp, &
        -0.11223517962794365581_dp, &
        0.80531772469021540831_dp, &
        81.821751339901788408_dp, &
        2469.4698692862211512_dp, &
        0.044122318085183012918_dp, &
        -0.079518763041684620447_dp, &
        0.69772416867602278727_dp, &
        227.47272029081342189_dp, &
        109814.98123849741001_dp, &
        0.016409813690482080952_dp, &
        -0.03575436391414749319_dp, &
        0.51110143542218032305_dp, &
        1399.6690733808849099_dp, &
        34247222.774507761876_dp &
        ], [5, 6])
    real(dp), parameter :: r2_ref(5, 6) = reshape([ &
        0.015442572266231105937_dp, &
        -0.041362620443715638039_dp, &
        0.99266334310602728232_dp, &
        -42.382610161521252609_dp, &
        -1657.4236486547522691_dp, &
        0.015442561063048606532_dp, &
        -0.041362598899892535667_dp, &
        0.99266321011526004441_dp, &
        -42.382639965478460103_dp, &
        -1657.4426900901161136_dp, &
        0.015431375637104220795_dp, &
        -0.041341087325068839051_dp, &
        0.99253039308540961855_dp, &
        -42.412345993480654288_dp, &
        -1676.5393078768534416_dp, &
        0.014898411093177567818_dp, &
        -0.040311632594015384788_dp, &
        0.98611423013428847844_dp, &
        -43.697044344923361893_dp, &
        -2811.1347563081983528_dp, &
        0.011129498536811594177_dp, &
        -0.032742339349476866535_dp, &
        0.93478962313403029575_dp, &
        -35.025510289109155794_dp, &
        -49181.972944050069877_dp, &
        0.0054458318704025685_dp, &
        -0.019837596710830351546_dp, &
        0.82169821433135918524_dp, &
        487.00004804685477912_dp, &
        5326163.0911108616127_dp &
        ], [5, 6])
    real(dp), parameter :: p3_ref(5, 6) = reshape([ &
        -0.0732421874998878479_dp, &
        0.10253906249985580444_dp, &
        -0.30761718749968276978_dp, &
        219.9462890628505394_dp, &
        19044.067383021389614_dp, &
        -0.07324207534801394453_dp, &
        0.10253891830458214749_dp, &
        -0.30761687027003313999_dp, &
        219.94663960198144645_dp, &
        19044.276273259554175_dp, &
        -0.073130148859046514059_dp, &
        0.10239500561890021669_dp, &
        -0.30730021483713402202_dp, &
        220.29691170166309061_dp, &
        19253.791559754611369_dp, &
        -0.067906975032505800934_dp, &
        0.095662661342294935978_dp, &
        -0.29237733428839311255_dp, &
        237.67989703259673146_dp, &
        31783.335623045090229_dp, &
        -0.036944438605527494218_dp, &
        0.054889137304666290969_dp, &
        -0.19598196468889673511_dp, &
        414.70783130317936849_dp, &
        669691.75740983729799_dp, &
        -0.0086802571009242959195_dp, &
        0.014983762923432314622_dp, &
        -0.0801889849292192823_dp, &
        1191.3975948174904056_dp, &
        89292657.266424156994_dp &
        ], [5, 6])
    real(dp), parameter :: r3_ref(5, 6) = reshape([ &
        -0.011203200277322589216_dp, &
        0.021543855388248550062_dp, &
        -0.13299094116472823053_dp, &
        -29.804055192024415593_dp, &
        -19041.380252268788595_dp, &
        -0.011203187127878233327_dp, &
        0.021543833904190070073_dp, &
        -0.13299085929291209921_dp, &
        -29.803918830894818306_dp, &
        -19041.528558454897505_dp, &
        -0.011190061591838103856_dp, &
        0.021522387273823157207_dp, &
        -0.13290911588820001443_dp, &
        -29.667566154309731652_dp, &
        -19190.064324768174899_dp, &
        -0.010571780307120559362_dp, &
        0.020508347694971261868_dp, &
        -0.12901091683406158608_dp, &
        -22.667213872868046291_dp, &
        -27442.500674242103198_dp, &
        -0.0066096822362821018165_dp, &
        0.013792762644153123009_dp, &
        -0.10118060469750718618_dp, &
        69.445289593539390443_dp, &
        -211885.12725161025193_dp, &
        -0.0021196021285175498754_dp, &
        0.0053543722677207498502_dp, &
        -0.05722636372959922349_dp, &
        707.40637670753638267_dp, &
        21798266.689802278032_dp &
        ], [5, 6])
    integer :: nfail = 0

    call test_mpmath_reference()
    call test_switch_continuity()
    call test_low_orders_and_domain()

    if (nfail > 0) then
        write (error_unit, "(a,i0,a)") "FAILED: ", nfail, " checks"
        error stop 1
    end if
    print "(a)", "toroidal split jet tests passed"

contains

    subroutine expect(label, value, reference, tol)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: value, reference, tol

        if (.not. (abs(value - reference) <= tol*abs(reference))) then
            nfail = nfail + 1
            write (error_unit, "(a,a,3es24.15)") "FAIL: ", label, value, &
                reference, abs(value - reference)/abs(reference)
        end if
    end subroutine expect

    subroutine test_mpmath_reference()
        ! nmax = 10 puts x - 1 <= 1e-3 on the series and x >= 1.05 on the
        ! Legendre-equation formulas.
        real(dp) :: p(0:3, 0:nmax), r(0:3, 0:nmax)
        character(len=48) :: label
        integer :: i, j

        do i = 1, size(x_ref)
            call toroidal_q_log_split_jet(nmax, x_ref(i), 3, p, r)
            do j = 1, size(n_ref)
                write (label, "(a,i0,a,es9.2)") "n=", n_ref(j), " x-1=", &
                    x_ref(i) - 1.0_dp
                call expect("p'' "//trim(label), p(2, n_ref(j)), p2_ref(j, i), 1.0e-11_dp)
                call expect("r'' "//trim(label), r(2, n_ref(j)), r2_ref(j, i), 1.0e-11_dp)
                call expect("p''' "//trim(label), p(3, n_ref(j)), p3_ref(j, i), 1.0e-11_dp)
                call expect("r''' "//trim(label), r(3, n_ref(j)), r3_ref(j, i), 1.0e-11_dp)
            end do
        end do
    end subroutine test_mpmath_reference

    subroutine test_switch_continuity()
        ! Series for t < min(0.2, 2/(nmax+1)^2), Legendre equation above:
        ! all orders agree across the switch to the change over the gap.
        integer, parameter :: ns(4) = [0, 1, 3, 10]
        real(dp) :: xs, d, pa(0:4, 0:10), ra(0:4, 0:10), pb(0:4, 0:10), &
            rb(0:4, 0:10)
        integer :: i, n, m, k

        do i = 1, size(ns)
            m = ns(i)
            xs = 1.0_dp + 2.0_dp*min(0.2_dp, 2.0_dp/real(m + 1, dp)**2)
            d = 1.0e-9_dp*(xs - 1.0_dp)
            call toroidal_q_log_split_jet(m, xs - d, 4, pa(:, 0:m), ra(:, 0:m))
            call toroidal_q_log_split_jet(m, xs + d, 4, pb(:, 0:m), rb(:, 0:m))
            do n = 0, m
                do k = 2, 4
                    call expect("p jet switch continuity", pb(k, n), pa(k, n), 1.0e-7_dp)
                    call expect("r jet switch continuity", rb(k, n), ra(k, n), 1.0e-7_dp)
                end do
            end do
        end do
    end subroutine test_switch_continuity

    subroutine test_low_orders_and_domain()
        real(dp), parameter :: xs(5) = [1.0000000000000002220446049250313_dp, &
            1.001_dp, 1.03_dp, 1.5_dp, 8.0_dp]
        real(dp) :: p(0:2, 0:6), r(0:2, 0:6), p0(0:6), r0(0:6), dp0(0:6), &
            dr0(0:6)
        integer :: i

        do i = 1, size(xs)
            call toroidal_q_log_split_jet(6, xs(i), 2, p, r)
            call toroidal_q_log_split(6, xs(i), p0, r0, dp0, dr0)
            if (any(p(0, :) /= p0) .or. any(r(0, :) /= r0) .or. &
                any(p(1, :) /= dp0) .or. any(r(1, :) /= dr0)) then
                nfail = nfail + 1
                write (error_unit, "(a,es10.3)") "FAIL: jet orders 0, 1 at x = ", xs(i)
            end if
        end do
        call toroidal_q_log_split_jet(2, 1.0_dp, 2, p(:, 0:2), r(:, 0:2))
        if (.not. all(ieee_is_nan(p(:, 0:2)))) then
            nfail = nfail + 1
            write (error_unit, "(a)") "FAIL: x = 1 jet must be NaN"
        end if
    end subroutine test_low_orders_and_domain

end program test_fortnum_special_toroidal_split_jet
