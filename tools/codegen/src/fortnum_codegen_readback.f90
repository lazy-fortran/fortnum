!> Semantic check of a generated source: read the written file back with
!> fortsym's Fortran parser and compare every emitted expression with the
!> fortsym expression it was rendered from. check_generated.sh compares
!> bytes against the committed copy and so cannot see an emitter that writes
!> the same wrong value every time; this check can.
module fortnum_codegen_readback
    use fortsym_string, only: str_t, str, chars
    use fortsym_expr, only: expr_t, sym, operator(-), operator(==)
    use fortsym_subs, only: subs
    use fortsym_dialect, only: dialect, DIA_FORTRAN
    use fortsym_parse, only: parse_expr_in
    use fortsym_fparse, only: logical_lines, find_assignment, parse_fortran_array, &
        parse_fortran_expr
    use fortsym_arena, only: arena_t, NK_FUNC
    use, intrinsic :: iso_fortran_env, only: int64, dp => real64
    use fortsym_subs, only: subs_many
    use fortsym_eval, only: binding_t, eval_expr, collect_free_symbols
    use fortsym_print, only: print_expr
    use fortsym_kernel, only: kernel_spec_t
    implicit none
    private

    public :: check_emitted, verified, record_checks, read_back
    public :: check_emitted_table, verify_emitted_table
    public :: check_emitted_constants, verify_emitted_constants
    public :: READBACK_FAILED, READBACK_EXACT, READBACK_PROBE

    !> Strength of a passed check: EXACT when the parsed expression is the
    !> rendered one node for node, PROBE when they differ in form and agree in
    !> value at fixed pseudo-random points.
    integer, parameter :: READBACK_FAILED = 0, READBACK_EXACT = 1, READBACK_PROBE = 2
    integer, parameter :: PROBE_POINTS = 64
    ! Rendering reassociates and rounds decimal constants, so agreement is
    ! relative and far above the unit roundoff, and far below any wrong term.
    real(dp), parameter :: PROBE_TOL = 1.0e-9_dp

contains

    !> Fail the generator unless every root reads back from the emitted
    !> source text `code`, exactly as it is written to the generated file, and
    !> return the text with the result recorded in its manifest. The text is
    !> checked on its own because one generated file may hold several kernels
    !> whose temporaries share names.
    function verified(code, spec, roots) result(new_code)
        character(*), intent(in) :: code
        type(kernel_spec_t), intent(in) :: spec
        type(expr_t), intent(in) :: roots(:)
        character(:), allocatable :: new_code
        integer :: strength, unit, k
        integer, allocatable :: per_root(:)
        type(str_t), allocatable :: targets(:), results(:)
        character(:), allocatable :: message, path
        logical :: ok

        path = scratch_path(chars(spec%name))
        open (newunit=unit, file=path, status="replace", action="write")
        if (mutation_requested()) then
            write (unit, "(a)") mutated(code, spec)
        else
            write (unit, "(a)") code
        end if
        close (unit)
        call check_emitted(path, spec, roots, strength, message, per_root)
        open (newunit=unit, file=path, status="old")
        close (unit, status="delete")
        if (strength == READBACK_FAILED) then
            write (*, "(a)") "readback of "//chars(spec%name)//" failed: "//message
            error stop 1
        end if
        call output_targets(spec, size(roots), targets, ok, message)
        allocate (results(size(roots)))
        do k = 1, size(roots)
            results(k) = str(merge("exact", "probe", per_root(k) == READBACK_EXACT))
        end do
        new_code = insert_checks_block(code, checks_block_text(targets, results))
    end function verified

    !> The readback result as a manifest block beside the cost block: one
    !> entry per checked symbol, "exact" or "probe". A symbol that was not
    !> checked has no entry.
    function checks_block_text(symbols, results, rounded) result(text)
        type(str_t), intent(in) :: symbols(:), results(:)
        logical, intent(in), optional :: rounded
        character(:), allocatable :: text
        type(str_t) :: certified(size(symbols))
        logical :: with_rounding
        integer :: k

        with_rounding = .false.
        if (present(rounded)) with_rounding = rounded
        text = '! checks: {'//achar(10)//'!   "readback": {'//achar(10)// &
            entries(symbols, results)//'!   }'
        if (with_rounding) then
            do k = 1, size(symbols)
                certified(k) = str("certified")
            end do
            text = text//','//achar(10)//'!   "correct_rounding": {'//achar(10)// &
                entries(symbols, certified)//'!   }'
        end if
        text = text//achar(10)//'! }'//achar(10)
    end function checks_block_text

    function entries(symbols, results) result(text)
        type(str_t), intent(in) :: symbols(:), results(:)
        character(:), allocatable :: text
        integer :: k

        text = ""
        do k = 1, size(symbols)
            text = text//'!     "'//chars(symbols(k))//'": "'//chars(results(k))//'"'
            if (k < size(symbols)) text = text//","
            text = text//achar(10)
        end do
    end function entries

    !> After the cost block, or after the "Regenerate with:" line where there
    !> is none, so that the manifest stays one comment block.
    function insert_checks_block(code, block) result(new_code)
        character(*), intent(in) :: code, block
        character(:), allocatable :: new_code
        integer :: pos, line_end

        pos = index(code, "! cost: {")
        if (pos > 0) then
            pos = pos + index(code(pos:), achar(10)//"! }"//achar(10))
        else
            pos = index(code, "! Regenerate with:")
        end if
        line_end = 0
        if (pos > 0) line_end = index(code(pos:), achar(10))
        if (line_end == 0) then
            new_code = code
            return
        end if
        line_end = pos + line_end - 1
        new_code = code(:line_end)//block//code(line_end + 1:)
    end function insert_checks_block

    !> Record exact readback of `symbols` in the manifest of the file at `path`.
    !> `rounded` adds the correct-rounding certificate of every constant.
    subroutine record_checks(path, symbols, rounded)
        character(*), intent(in) :: path
        type(str_t), intent(in) :: symbols(:)
        logical, intent(in), optional :: rounded
        character(:), allocatable :: code
        type(str_t), allocatable :: results(:)
        integer :: unit, bytes, k

        open (newunit=unit, file=path, status="old", action="read", access="stream", &
            form="unformatted")
        inquire (unit=unit, size=bytes)
        allocate (character(len=bytes) :: code)
        read (unit) code
        close (unit)
        allocate (results(size(symbols)))
        do k = 1, size(symbols)
            results(k) = str("exact")
        end do
        code = insert_checks_block(code, checks_block_text(symbols, results, rounded))
        open (newunit=unit, file=path, status="replace", action="write", access="stream", &
            form="unformatted")
        write (unit) code
        close (unit)
    end subroutine record_checks

    !> The expression the emitted text `code` assigns to output `k` of
    !> `spec`, with the CSE temporaries substituted, in the arena of `like`.
    subroutine read_back(code, spec, k, like, e, ok, message)
        character(*), intent(in) :: code
        type(kernel_spec_t), intent(in) :: spec
        integer, intent(in) :: k
        type(expr_t), intent(in) :: like
        type(expr_t), intent(out) :: e
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t), allocatable :: lines(:), targets(:), kept(:)
        character(:), allocatable :: path
        integer :: unit, n

        if (allocated(spec%output_references)) then
            targets = spec%output_references
        else
            targets = spec%outputs
        end if
        path = scratch_path(chars(spec%name))
        open (newunit=unit, file=path, status="replace", action="write")
        write (unit, "(a)") code
        close (unit)
        call logical_lines(path, lines, n, ok, message)
        open (newunit=unit, file=path, status="old")
        close (unit, status="delete")
        if (.not. ok) return
        kept = [targets, names_of(spec%args), names_of(spec%locals)]
        call read_resolved(like, lines, n, chars(targets(k)), kept, 0, e, ok, message)
    end subroutine read_back

    !> FORTNUM_CODEGEN_READBACK_MUTATE=1 makes the check read a copy of the
    !> source whose first output is scaled by 3/2, so that every generator can
    !> show that it rejects a wrong expression.
    logical function mutation_requested()
        character(len=8) :: value
        integer :: length, status

        call get_environment_variable("FORTNUM_CODEGEN_READBACK_MUTATE", value, length, status)
        mutation_requested = status == 0 .and. trim(value) == "1"
    end function mutation_requested

    function mutated(code, spec) result(text)
        character(*), intent(in) :: code
        type(kernel_spec_t), intent(in) :: spec
        character(:), allocatable :: text, target, line, head
        logical :: inside
        integer :: start, finish, eq

        text = ""
        if (allocated(spec%output_references)) then
            target = lower(chars(spec%output_references(1)))
        else
            target = lower(chars(spec%outputs(1)))
        end if
        inside = .false.
        start = 1
        do while (start <= len(code))
            finish = index(code(start:), achar(10))
            if (finish == 0) then
                finish = len(code) + 1
            else
                finish = start + finish - 1
            end if
            line = code(start:finish - 1)
            if (.not. inside) then
                eq = index(line, "=")
                if (eq > 0) then
                    head = lower(adjustl(line(:eq - 1)))
                    if (trim(head) == target) then
                        line = line(:eq)//" 1.5_dp*("//line(eq + 1:)
                        inside = .true.
                    end if
                end if
            end if
            if (inside) then
                if (len_trim(line) == 0) then
                    inside = .false.
                else if (line(len_trim(line):len_trim(line)) /= "&") then
                    line = trim(line)//")"
                    inside = .false.
                end if
            end if
            text = text//line//achar(10)
            start = finish + 1
        end do
    end function mutated

    function scratch_path(name) result(path)
        character(*), intent(in) :: name
        character(:), allocatable :: path
        character(len=4096) :: directory
        integer :: length, status

        call get_environment_variable("TMPDIR", directory, length, status)
        if (status /= 0 .or. length == 0) directory = "/tmp"
        path = trim(directory)//"/fortnum_codegen_readback_"//name//".f90"
    end function scratch_path

    !> Read back the assignment to each output of `spec` in `path`, substitute
    !> the CSE temporaries the emitter introduced and compare with `roots`.
    !> `strength` is the weakest result over all roots.
    subroutine check_emitted(path, spec, roots, strength, message, per_root)
        character(*), intent(in) :: path
        type(kernel_spec_t), intent(in) :: spec
        type(expr_t), intent(in) :: roots(:)
        integer, intent(out) :: strength
        character(:), allocatable, intent(out) :: message
        integer, allocatable, intent(out), optional :: per_root(:)
        type(str_t), allocatable :: lines(:), targets(:), kept(:), used(:), names(:)
        type(expr_t) :: back
        logical :: ok, clean
        integer :: n, k, j

        strength = READBACK_FAILED
        allocate (used(0))
        if (present(per_root)) then
            allocate (per_root(size(roots)))
            per_root = READBACK_EXACT
        end if
        call output_targets(spec, size(roots), targets, ok, message)
        if (.not. ok) return
        call logical_lines(path, lines, n, ok, message)
        if (.not. ok) return
        kept = [targets, names_of(spec%args), names_of(spec%locals)]

        strength = READBACK_EXACT
        do k = 1, size(roots)
            call read_resolved(roots(k), lines, n, chars(targets(k)), kept, 0, back, ok, message)
            if (.not. ok) then
                strength = READBACK_FAILED
                return
            end if
            call collect_free_symbols(back, names)
            do j = 1, size(names)
                if (.not. any_name(used, chars(names(j)))) used = [used, names(j)]
            end do
            if (back == roots(k)) cycle
            call probe_equal(roots(k), back, clean)
            if (.not. clean) then
                strength = READBACK_FAILED
                message = chars(targets(k))//": expected "//chars(print_expr(roots(k)))// &
                    ", read back "//chars(print_expr(back))
                return
            end if
            strength = READBACK_PROBE
            if (present(per_root)) per_root(k) = READBACK_PROBE
        end do
        ! A scalar argument that no emitted expression reads is a wrong
        ! signature, the symptom of the str_t reshape defect of #65.
        if (allocated(spec%args)) then
            do j = 1, size(spec%args)
                if (.not. scalar_argument(spec, j)) cycle
                if (any_name(used, chars(spec%args(j)))) cycle
                strength = READBACK_FAILED
                message = "argument "//chars(spec%args(j))//" is read by no emitted expression"
                return
            end do
        end if
        message = ""
    end subroutine check_emitted

    logical function scalar_argument(spec, j)
        type(kernel_spec_t), intent(in) :: spec
        integer, intent(in) :: j

        scalar_argument = index(chars(spec%args(j)), "(") == 0 .and. &
            index(chars(spec%args(j)), "%") == 0
        if (allocated(spec%arg_shapes)) then
            if (size(spec%arg_shapes) >= j) scalar_argument = scalar_argument .and. &
                len_trim(chars(spec%arg_shapes(j))) == 0
        end if
        if (allocated(spec%arg_types)) then
            if (size(spec%arg_types) >= j) scalar_argument = scalar_argument .and. &
                index(chars(spec%arg_types(j)), "type(") == 0
        end if
    end function scalar_argument

    !> Fail the generator unless the constant table `symbol` in `path` reads
    !> back as exactly the doubles `values`, in the order of the constructor.
    subroutine verify_emitted_table(path, symbol, values)
        character(*), intent(in) :: path, symbol
        real(dp), intent(in) :: values(:)
        logical :: ok
        character(:), allocatable :: message

        call check_emitted_table(path, symbol, values, ok, message)
        if (.not. ok) then
            write (*, "(a)") "readback of "//path//" failed: "//message
            error stop 1
        end if
    end subroutine verify_emitted_table

    !> A decimal constant names one double. The check is exact: the text read
    !> back must convert to the very double the generator rounded to.
    subroutine check_emitted_table(path, symbol, values, ok, message)
        character(*), intent(in) :: path, symbol
        real(dp), intent(in) :: values(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(arena_t), target :: arena
        type(expr_t), allocatable :: back(:)
        integer :: n, k

        call read_constructor(arena, path, symbol, back, n, ok, message)
        if (.not. ok) then
            message = symbol//": "//message
            return
        end if
        if (n /= size(values)) then
            ok = .false.
            message = symbol//": read back "//integer_text(n)//" of "// &
                integer_text(size(values))//" elements"
            return
        end if
        do k = 1, n
            call check_constant(back(k), expected(values, k), symbol//"("//integer_text(k)//")", &
                ok, message)
            if (.not. ok) return
        end do
    end subroutine check_emitted_table

    !> Elements of the array constructor bound to `symbol`, also when it is
    !> wrapped in reshape or transpose(reshape(...)) for a rank-two table. The
    !> order is that of the constructor text.
    subroutine read_constructor(arena, path, symbol, elements, n, ok, message)
        type(arena_t), target, intent(inout) :: arena
        character(*), intent(in) :: path, symbol
        type(expr_t), allocatable, intent(out) :: elements(:)
        integer, intent(out) :: n
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(str_t), allocatable :: lines(:)
        character(:), allocatable :: rhs, body, item
        integer :: count, first, last, depth, k, start

        call logical_lines(path, lines, count, ok, message)
        if (.not. ok) return
        call find_assignment(lines, count, symbol, rhs, ok, message)
        if (.not. ok) return
        first = index(rhs, "[")
        last = index(rhs, "]", back=.true.)
        if (index(lower(rhs), "reshape(") == 0) then
            ! Plain constructors keep fortsym's own reader.
            call parse_fortran_array(arena, path, symbol, elements, n, ok, message)
            return
        end if
        depth = 0
        do k = first, len(rhs)
            if (rhs(k:k) == "[" .or. rhs(k:k) == "(") depth = depth + 1
            if (rhs(k:k) == "]" .or. rhs(k:k) == ")") depth = depth - 1
            if (depth == 0) then
                last = k
                exit
            end if
        end do
        body = rhs(first + 1:last - 1)
        if (index(body, "::") > 0) body = body(index(body, "::") + 2:)
        allocate (elements(0))
        depth = 0
        start = 1
        do k = 1, len(body) + 1
            if (k <= len(body)) then
                if (body(k:k) == "(" .or. body(k:k) == "[") depth = depth + 1
                if (body(k:k) == ")" .or. body(k:k) == "]") depth = depth - 1
                if (body(k:k) /= "," .or. depth /= 0) cycle
            end if
            item = trim(adjustl(body(start:k - 1)))
            start = k + 1
            elements = [elements, parse_expr_in(arena, item, dialect(DIA_FORTRAN), ok, message)]
            if (.not. ok) then
                message = "element "//integer_text(size(elements))//": "//message
                return
            end if
        end do
        n = size(elements)
        ok = .true.
        message = ""
    end subroutine read_constructor

    !> The same for named scalar constants, `real(dp), parameter :: name = value`.
    subroutine verify_emitted_constants(path, names, values)
        character(*), intent(in) :: path
        type(str_t), intent(in) :: names(:)
        real(dp), intent(in) :: values(:)
        logical :: ok
        character(:), allocatable :: message

        call check_emitted_constants(path, names, values, ok, message)
        if (.not. ok) then
            write (*, "(a)") "readback of "//path//" failed: "//message
            error stop 1
        end if
    end subroutine verify_emitted_constants

    subroutine check_emitted_constants(path, names, values, ok, message)
        character(*), intent(in) :: path
        type(str_t), intent(in) :: names(:)
        real(dp), intent(in) :: values(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(arena_t), target :: arena
        type(expr_t) :: back
        integer :: k

        do k = 1, size(names)
            back = parse_fortran_expr(arena, path, chars(names(k)), ok, message)
            if (.not. ok) return
            call check_constant(back, expected(values, k), chars(names(k)), ok, message)
            if (.not. ok) return
        end do
    end subroutine check_emitted_constants

    subroutine check_constant(back, value, label, ok, message)
        type(expr_t), intent(in) :: back
        real(dp), intent(in) :: value
        character(*), intent(in) :: label
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        type(binding_t) :: none
        real(dp) :: found
        character(len=32) :: expected_text, found_text

        allocate (none%names(0), none%values(0))
        found = eval_expr(back, none, ok)
        ok = ok .and. found == value
        message = ""
        if (.not. ok) then
            write (expected_text, "(es26.17e3)") value
            write (found_text, "(es26.17e3)") found
            message = label//": expected "//trim(adjustl(expected_text))// &
                ", read back "//trim(adjustl(found_text))
        end if
    end subroutine check_constant

    !> Under FORTNUM_CODEGEN_READBACK_MUTATE=1 the first constant is expected
    !> one ulp away from the emitted one, which an exact check must reject.
    function expected(values, k) result(value)
        real(dp), intent(in) :: values(:)
        integer, intent(in) :: k
        real(dp) :: value

        value = values(k)
        if (k == 1 .and. mutation_requested()) value = nearest(value, 1.0_dp)
    end function expected

    pure function integer_text(value) result(text)
        integer, intent(in) :: value
        character(:), allocatable :: text
        character(len=12) :: buffer

        write (buffer, "(i0)") value
        text = trim(buffer)
    end function integer_text

    !> Parse the right-hand side assigned to `target` and replace every free
    !> symbol that is itself assigned in the file and is not an argument,
    !> output or declared local: those are the emitter's CSE temporaries.
    recursive subroutine read_resolved(like, lines, n, target, kept, depth, e, ok, message)
        type(expr_t), intent(in) :: like
        type(str_t), intent(in) :: lines(:)
        integer, intent(in) :: n, depth
        character(*), intent(in) :: target
        type(str_t), intent(in) :: kept(:)
        type(expr_t), intent(out) :: e
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message
        character(:), allocatable :: rhs, ignored
        type(str_t), allocatable :: names(:)
        type(expr_t) :: temporary
        logical :: assigned
        integer :: k

        if (depth > 10000) then
            ok = .false.
            message = target//": temporaries do not terminate"
            return
        end if
        call find_assignment(lines, n, target, rhs, ok, message)
        if (.not. ok) return
        e = parse_expr_in(like%a, rhs, dialect(DIA_FORTRAN), ok, message)
        if (.not. ok) then
            message = target//": "//message
            return
        end if
        e = without_kind_conversions(e)
        call collect_free_symbols(e, names)
        do k = 1, size(names)
            if (any_name(kept, chars(names(k)))) cycle
            call find_assignment(lines, n, chars(names(k)), ignored, assigned, message)
            if (.not. assigned) cycle
            call read_resolved(like, lines, n, chars(names(k)), kept, depth + 1, &
                temporary, ok, message)
            if (.not. ok) return
            e = subs(e, sym(like%a, chars(names(k))), temporary)
        end do
        ok = .true.
        message = ""
    end subroutine read_resolved

    !> True when `expected` and `found` agree at PROBE_POINTS points where both
    !> are defined, and at least one such point exists. The points are fixed so
    !> that a failure reproduces.
    subroutine probe_equal(expected, found, clean)
        type(expr_t), intent(in) :: expected, found
        logical, intent(out) :: clean
        type(binding_t) :: b
        type(str_t), allocatable :: names(:), more(:)
        real(dp) :: u, v
        integer(int64) :: seed
        logical :: defined_u, defined_v
        integer :: k, j, tried

        call collect_free_symbols(expected, names)
        call collect_free_symbols(found, more)
        do j = 1, size(more)
            if (.not. any_name(names, chars(more(j)))) names = [names, more(j)]
        end do
        b%n = size(names)
        allocate (b%names(b%n), b%values(b%n))
        if (b%n > 0) b%names = names
        seed = 20261213_int64
        tried = 0
        clean = .false.
        do k = 1, PROBE_POINTS
            do j = 1, b%n
                seed = 6364136223846793005_int64*seed + 1442695040888963407_int64
                b%values(j) = 0.25_dp + 1.25_dp*real(ishft(seed, -11), dp)/2.0_dp**53
            end do
            u = eval_expr(expected, b, defined_u)
            v = eval_expr(found, b, defined_v)
            if (.not. (defined_u .and. defined_v)) cycle
            if (abs(u - v) > PROBE_TOL*max(abs(u), abs(v), tiny(1.0_dp))) return
            tried = tried + 1
        end do
        clean = tried > 0
    end subroutine probe_equal

    !> The emitter writes `real(5, kind=kind(0.0_dp))` to keep an integer
    !> quotient real. The value is the first argument.
    function without_kind_conversions(e) result(r)
        type(expr_t), intent(in) :: e
        type(expr_t) :: r
        type(expr_t), allocatable :: old(:), new(:)

        allocate (old(0), new(0))
        call collect_conversions(e, old, new)
        r = e
        if (size(old) > 0) r = subs_many(e, old, new)
    end function without_kind_conversions

    recursive subroutine collect_conversions(e, old, new)
        type(expr_t), intent(in) :: e
        type(expr_t), allocatable, intent(inout) :: old(:), new(:)
        integer :: k

        if (e%kind() == NK_FUNC) then
            if (lower(chars(e%name())) == "real" .and. e%nargs() >= 1) then
                old = [old, e]
                new = [new, without_kind_conversions(e%arg(1))]
                return
            end if
        end if
        do k = 1, e%nargs()
            call collect_conversions(e%arg(k), old, new)
        end do
    end subroutine collect_conversions

    subroutine output_targets(spec, count, targets, ok, message)
        type(kernel_spec_t), intent(in) :: spec
        integer, intent(in) :: count
        type(str_t), allocatable, intent(out) :: targets(:)
        logical, intent(out) :: ok
        character(:), allocatable, intent(out) :: message

        ok = .true.
        message = ""
        if (allocated(spec%output_references)) then
            targets = spec%output_references
        else if (allocated(spec%outputs)) then
            targets = spec%outputs
        else
            allocate (targets(0))
        end if
        if (size(targets) /= count) then
            ok = .false.
            message = "kernel has no one-to-one output target per root"
        end if
    end subroutine output_targets

    function names_of(list) result(names)
        type(str_t), allocatable, intent(in) :: list(:)
        type(str_t), allocatable :: names(:)
        integer :: k, cut
        character(:), allocatable :: text

        if (.not. allocated(list)) then
            allocate (names(0))
            return
        end if
        allocate (names(size(list)))
        do k = 1, size(list)
            text = chars(list(k))
            cut = index(text, "(")
            if (cut > 0) text = text(:cut - 1)
            names(k) = str(trim(text))
        end do
    end function names_of

    pure function lower(text) result(r)
        character(*), intent(in) :: text
        character(len(text)) :: r
        integer :: k, c

        r = text
        do k = 1, len(text)
            c = iachar(text(k:k))
            if (c >= iachar("A") .and. c <= iachar("Z")) r(k:k) = achar(c + 32)
        end do
    end function lower

    function any_name(list, name) result(found)
        type(str_t), intent(in) :: list(:)
        character(*), intent(in) :: name
        logical :: found
        integer :: k

        found = .false.
        do k = 1, size(list)
            if (lower(chars(list(k))) == lower(name)) then
                found = .true.
                return
            end if
        end do
    end function any_name

end module fortnum_codegen_readback
