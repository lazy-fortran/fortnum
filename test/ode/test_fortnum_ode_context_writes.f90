module context_writes_counter
    !! Callbacks that count their calls through a pointer in the context.
    use fortnum_kinds, only: dp
    implicit none
    private
    public :: counter_t, decay, square_root

    type :: counter_t
        integer, pointer :: calls => null()
    end type

contains

    subroutine decay(t, y, dydt, ctx)
        real(dp), intent(in) :: t, y(:)
        real(dp), intent(out) :: dydt(:)
        class(*), intent(in), optional :: ctx
        dydt = -y + 0*t
        select type (ctx)
        type is (counter_t)
            ctx%calls = ctx%calls + 1
        end select
    end subroutine

    subroutine square_root(x, f, jac, ctx)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: f(:), jac(:, :)
        class(*), intent(in), optional :: ctx
        f = x**2 - 2
        jac(1, 1) = 2*x(1)
        select type (ctx)
        type is (counter_t)
            ctx%calls = ctx%calls + 1
        end select
    end subroutine

end module context_writes_counter

program test_fortnum_ode_context_writes
    !! A callback may define the target of a pointer component of the
    !! context, which the solvers receive without changing it. A caller whose
    !! counter is local must see those writes after the call: the count
    !! reaches the solver's own count of evaluations (Cash-Karp: six stages;
    !! ode_integrate does not count the evaluation that sizes its first step).
    use fortnum_kinds, only: dp
    use fortnum_ode, only: ode_problem_t, ode_workspace_t, ode_solution_t, &
        ode_integrate
    use fortnum_ode_cash_karp, only: cash_karp_step
    use fortnum_multiroot, only: multiroot_hybrid
    use fortnum_status, only: fortnum_status_t
    use context_writes_counter, only: counter_t, decay, square_root
    implicit none
    integer :: failures, calls, expected

    failures = 0
    call integrate(calls, expected)
    print '(a,2i6)', 'ode_integrate calls, solver count ', calls, expected
    call check(expected > 0 .and. calls >= expected, &
        'ode_integrate: the callback count reaches the caller')
    call step(calls, expected)
    call check(calls == 6 .and. expected == 6, &
        'cash_karp_step: the callback count reaches the caller')
    call solve(calls)
    call check(calls > 0, 'multiroot_hybrid: the callback count reaches the caller')
    if (failures /= 0) error stop 1
    print '(a)', 'PASS ode context writes'

contains

    subroutine integrate(count, nfev)
        integer, intent(out) :: count, nfev
        integer, target :: calls
        type(counter_t) :: counter
        type(ode_problem_t) :: problem
        type(ode_workspace_t) :: work
        type(ode_solution_t) :: solution
        type(fortnum_status_t) :: status
        calls = 0
        counter%calls => calls
        problem%rhs => decay
        problem%t0 = 0; problem%t1 = 1; problem%y0 = [1.0_dp]
        call ode_integrate(problem, work, solution, status, counter)
        count = calls
        nfev = solution%nfev
        if (status%code /= 0) nfev = -1
    end subroutine

    subroutine step(count, nfev)
        integer, intent(out) :: count, nfev
        integer, target :: calls
        type(counter_t) :: counter
        real(dp) :: y(1), k(1, 6), ytmp(1), y5(1), yerr(1)
        calls = 0
        counter%calls => calls
        nfev = 0; y = 1
        call cash_karp_step(decay, 0.0_dp, y, 0.1_dp, .false., k(:, 1), k(:, 2), &
            k(:, 3), k(:, 4), k(:, 5), k(:, 6), ytmp, y5, yerr, nfev, counter)
        count = calls
    end subroutine

    subroutine solve(count)
        integer, intent(out) :: count
        integer, target :: calls
        type(counter_t) :: counter
        type(fortnum_status_t) :: status
        real(dp) :: root(1)
        calls = 0
        counter%calls => calls
        call multiroot_hybrid(square_root, 1, [1.0_dp], root, status, ctx=counter)
        count = calls
        if (status%code /= 0 .or. abs(root(1) - sqrt(2.0_dp)) > 1.0e-10_dp) count = -1
    end subroutine

    subroutine check(condition, description)
        logical, intent(in) :: condition
        character(*), intent(in) :: description
        if (condition) then
            print '(2a)', 'PASS ', description
        else
            print '(2a)', 'FAIL ', description
            failures = failures + 1
        end if
    end subroutine

end program test_fortnum_ode_context_writes
