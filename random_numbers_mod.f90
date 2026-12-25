! =============================================================================
!  random_numbers_mod.f90
!
!  PCG64-DXSM pseudo-random generator (O'Neill; the default generator of
!  NumPy >= 1.21 as numpy.random.PCG64DXSM) plus non-uniform deviates.
!  The raw 64-bit output is bit-identical to NumPy's PCG64DXSM for the same
!  128-bit (state, increment) pair; see test_random_numbers.f90.
!
!  Two ways to use it:
!
!  1) Object API (recommended; thread-safe, reproducible):
!        type(rng_t) :: r
!        call rng_seed(r, seed, stream)        ! one object per walker / thread
!        x = rng_uniform(r); g = rng_normal(r) ; ...
!     Different (seed, stream) pairs give different 128-bit states AND
!     different increments, so streams are statistically independent.
!     rng_advance(r, n) jumps ahead by n draws in O(log n) operations.
!
!  2) Legacy API (same names as before: ran2, rnor, power, levy, expdev,
!     pcg_random, init_random_numbers). The hidden global generator is
!     OpenMP THREADPRIVATE: call init_random_numbers inside the parallel
!     region, once per thread (it adds the thread number to the stream).
!
!  Compile with gfortran (needs 128-bit integers, i.e. integer(16)):
!     gfortran -O3 -fwrapv [-fopenmp] precision_kind_mod.f90 random_numbers_mod.f90 ...
!  -fwrapv is REQUIRED: the generator relies on two's-complement wrap-around
!  of 128-bit integer multiplication. Intel ifx/ifort do not provide 128-bit
!  integers, so this module compiles with gfortran only.
! =============================================================================
module pcg64_module
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  private
  public :: i128, rng_t, pcg64_set_state, pcg64_next_u64, pcg64_advance

  integer, parameter :: i128 = selected_int_kind(38)   ! -1 (compile error) if not supported

  ! LCG multiplier of PCG64-DXSM ("cheap multiplier", 64 bit): 0xDA942042E4DD58B5
  integer(i128), parameter :: CHEAP_MULT = 15750249268501108917_i128
  integer(i128), parameter :: MASK64 = 18446744073709551615_i128     ! 2**64 - 1
  integer(i128), parameter :: TWO63  = 9223372036854775808_i128      ! 2**63
  integer(i128), parameter :: TWO64  = 18446744073709551616_i128     ! 2**64

  type :: rng_t
     integer(i128) :: state = 0_i128
     integer(i128) :: inc   = 1_i128          ! must be odd
     logical       :: have_normal = .false.   ! Box-Muller cache (per object)
     real(kind(1.d0)) :: spare_normal = 0.d0
     integer(int64) :: seed = 0_int64, stream = 0_int64   ! as passed to rng_seed
  end type rng_t

contains

  ! Set the raw 128-bit state and increment (as NumPy's bit_generator.state).
  subroutine pcg64_set_state(r, state, inc)
    type(rng_t), intent(inout) :: r
    integer(i128), intent(in) :: state, inc
    r%state = state
    r%inc = ior(inc, 1_i128)
    r%have_normal = .false.
  end subroutine pcg64_set_state

  ! Reinterpret the low 64 bits of a 128-bit value as a signed 64-bit integer
  pure function low64(x) result(res)
    integer(i128), intent(in) :: x
    integer(int64) :: res
    integer(i128) :: y
    y = iand(x, MASK64)
    if (y >= TWO63) y = y - TWO64
    res = int(y, int64)
  end function low64

  ! Next raw 64-bit output (bit pattern of an unsigned 64-bit integer)
  function pcg64_next_u64(r) result(res)
    type(rng_t), intent(inout) :: r
    integer(int64) :: res
    integer(i128) :: hi, lo
    hi = iand(ishft(r%state, -64), MASK64)        ! output uses the pre-iterated state
    lo = ior(iand(r%state, MASK64), 1_i128)
    hi = ieor(hi, ishft(hi, -32))
    hi = iand(hi*CHEAP_MULT, MASK64)
    hi = ieor(hi, ishft(hi, -48))
    hi = hi*lo                                    ! low 64 bits kept by low64
    r%state = r%state*CHEAP_MULT + r%inc          ! 128-bit LCG step, wraps mod 2**128
    res = low64(hi)
  end function pcg64_next_u64

  ! Jump ahead by delta >= 0 draws (Brown's algorithm), O(log delta)
  subroutine pcg64_advance(r, delta)
    type(rng_t), intent(inout) :: r
    integer(i128), intent(in) :: delta
    integer(i128) :: acc_mult, acc_plus, cur_mult, cur_plus, d
    acc_mult = 1_i128; acc_plus = 0_i128
    cur_mult = CHEAP_MULT; cur_plus = r%inc; d = delta
    do while (d > 0_i128)
       if (iand(d, 1_i128) == 1_i128) then
          acc_mult = acc_mult*cur_mult
          acc_plus = acc_plus*cur_mult + cur_plus
       end if
       cur_plus = (cur_mult + 1_i128)*cur_plus
       cur_mult = cur_mult*cur_mult
       d = ishft(d, -1)
    end do
    r%state = acc_mult*r%state + acc_plus
    r%have_normal = .false.
  end subroutine pcg64_advance

end module pcg64_module


module random_numbers_mod
  use, intrinsic :: iso_fortran_env, only: int32, int64
  use precision_kind_mod, only: dp
  use pcg64_module
  implicit none
  private

  ! ---- object API ----
  public :: rng_t, rng_seed, rng_u64, rng_uniform, rng_uniform_open, rng_normal, &
            rng_exponential, rng_power, rng_levy, rng_advance, pcg64_set_state
  ! ---- legacy API (global, threadprivate generator) ----
  public :: init_random_numbers, pcg_random, get_host_id, get_seed_used
  public :: ran2, rnor, power, levy, expdev

  real(dp), parameter :: PI = 3.14159265358979323846264338327950288_dp
  real(dp), parameter :: TWO_M53 = 1.0_dp/9007199254740992.0_dp          ! 2**-53

  type(rng_t), save :: global_rng
  logical, save :: global_ready = .false.
  !$omp threadprivate(global_rng, global_ready)

contains

  ! ===========================================================================
  !  Seeding
  ! ===========================================================================
  ! SplitMix64 step (Steele, Lea, Flood 2014); used only to expand seeds
  function splitmix64(x) result(z)
    integer(int64), intent(inout) :: x
    integer(int64) :: z
    x = x + int(z'9E3779B97F4A7C15', int64)
    z = x
    z = ieor(z, ishft(z, -30))*int(z'BF58476D1CE4E5B9', int64)
    z = ieor(z, ishft(z, -27))*int(z'94D049BB133111EB', int64)
    z = ieor(z, ishft(z, -31))
  end function splitmix64

  pure function u64_to_i128(x) result(y)       ! unsigned reinterpretation
    integer(int64), intent(in) :: x
    integer(i128) :: y
    y = int(x, i128)
    if (y < 0_i128) y = y + 18446744073709551616_i128
  end function u64_to_i128

  ! Seed object r from (seed, stream). Both the 128-bit state and the odd
  ! increment are derived by hashing (seed, stream), so neighbouring stream
  ! numbers give unrelated generators.
  subroutine rng_seed(r, seed, stream)
    type(rng_t), intent(out) :: r
    integer(int64), intent(in) :: seed
    integer(int64), intent(in), optional :: stream
    integer(int64) :: x, w(4), s
    integer :: i
    s = 0_int64; if (present(stream)) s = stream
    x = ieor(seed, splitmix64_const(s))
    do i = 1, 4
       w(i) = splitmix64(x)
    end do
    r%state = ior(ishft(u64_to_i128(w(1)), 64), u64_to_i128(w(2)))
    r%inc   = ior(ior(ishft(u64_to_i128(w(3)), 64), u64_to_i128(w(4))), 1_i128)
    r%have_normal = .false.
    r%seed = seed; r%stream = s
    x = pcg64_next_u64(r)          ! discard first output
  end subroutine rng_seed

  function splitmix64_const(s) result(z)        ! hash of the stream number
    integer(int64), intent(in) :: s
    integer(int64) :: z, x
    x = s*int(z'D1B54A32D192ED03', int64)
    z = splitmix64(x)
  end function splitmix64_const

  subroutine rng_advance(r, n)
    type(rng_t), intent(inout) :: r
    integer(int64), intent(in) :: n
    call pcg64_advance(r, int(n, i128))
  end subroutine rng_advance

  ! ===========================================================================
  !  Object API: deviates
  ! ===========================================================================
  function rng_u64(r) result(res)
    type(rng_t), intent(inout) :: r
    integer(int64) :: res
    res = pcg64_next_u64(r)
  end function rng_u64

  function rng_uniform(r) result(u)                 ! [0, 1), multiples of 2**-53
    type(rng_t), intent(inout) :: r
    real(dp) :: u
    u = real(ishft(pcg64_next_u64(r), -11), dp)*TWO_M53
  end function rng_uniform

  function rng_uniform_open(r) result(u)            ! (0, 1): safe for log, x**(-a)
    type(rng_t), intent(inout) :: r
    real(dp) :: u
    u = (real(ishft(pcg64_next_u64(r), -11), dp) + 0.5_dp)*TWO_M53
  end function rng_uniform_open

!  function rng_normal(r) result(g)                  ! N(0,1), Box-Muller, cached pair
!    type(rng_t), intent(inout) :: r
!    real(dp) :: g, rad, phi
!    if (r%have_normal) then
!       g = r%spare_normal; r%have_normal = .false.; return
!    end if
!    rad = sqrt(-2.0_dp*log(rng_uniform_open(r)))
!    phi = 2.0_dp*PI*rng_uniform(r)
!    g = rad*cos(phi)
!    r%spare_normal = rad*sin(phi); r%have_normal = .true.
!  end function rng_normal
  
  function rng_normal(r) result(g)                  ! N(0,1), Marsaglia polar, cached pair
    type(rng_t), intent(inout) :: r
    real(dp) :: g, u1, u2, s, fac

    if (r%have_normal) then
       g = r%spare_normal
       r%have_normal = .false.
       return
    end if

    do
       u1 = 2.0_dp * rng_uniform(r) - 1.0_dp        ! (-1, 1)
       u2 = 2.0_dp * rng_uniform(r) - 1.0_dp
       s  = u1*u1 + u2*u2
       if (s > 0.0_dp .and. s < 1.0_dp) exit
    end do

    fac = sqrt(-2.0_dp * log(s) / s)
    g = u1 * fac
    r%spare_normal = u2 * fac
    r%have_normal  = .true.
  end function rng_normal

  function rng_exponential(r) result(e)             ! Exp(1)
    type(rng_t), intent(inout) :: r
    real(dp) :: e
    e = -log(rng_uniform_open(r))
  end function rng_exponential

  ! t0*(U**alpha - 1), U uniform on (0,1). For alpha < 0 this is a Pareto-type
  ! (Lomax) deviate with P(X > x) = (1 + x/t0)**(1/alpha), x >= 0.
  function rng_power(r, alpha, t0) result(x)
    type(rng_t), intent(inout) :: r
    real(dp), intent(in) :: alpha, t0
    real(dp) :: x
    x = t0*(rng_uniform_open(r)**alpha - 1.0_dp)
  end function rng_power

  ! Stable deviate S(alpha, beta, sigma, mu) in the Samorodnitsky-Taqqu (S1)
  ! parameterisation, by the Chambers-Mallows-Stuck method (as in
  ! scipy.stats.levy_stable with its default S1 parameterisation).
  ! 0 < alpha <= 2, -1 <= beta <= 1, sigma > 0.
  function rng_levy(r, alpha, sigma, beta, mu) result(x)
    type(rng_t), intent(inout) :: r
    real(dp), intent(in) :: alpha, sigma, beta, mu
    real(dp) :: x, v, w, b, s, hp
    hp = 0.5_dp*PI
    v = PI*(rng_uniform_open(r) - 0.5_dp)          ! uniform on (-pi/2, pi/2)
    w = rng_exponential(r)
    if (alpha /= 1.0_dp) then
       b = atan(beta*tan(hp*alpha))/alpha
       s = (1.0_dp + (beta*tan(hp*alpha))**2)**(0.5_dp/alpha)
       x = s*sin(alpha*(v + b))/cos(v)**(1.0_dp/alpha) &
             *(cos(v - alpha*(v + b))/w)**((1.0_dp - alpha)/alpha)
       x = sigma*x + mu
    else
       x = ((hp + beta*v)*tan(v) - beta*log(hp*w*cos(v)/(hp + beta*v)))/hp
       x = sigma*x + beta*sigma*log(sigma)/hp + mu
    end if
  end function rng_levy

  ! ===========================================================================
  !  Legacy API on a hidden, OpenMP-threadprivate generator
  ! ===========================================================================
  ! FNV-1a 64-bit hash of the host name (falls back to USER); positive int32
  integer function get_host_id()
    character(len=256) :: name
    integer :: status, i
    integer(int64) :: hsh
    call get_environment_variable('HOSTNAME', name, status=status)
    if (status /= 0 .or. len_trim(name) == 0) call get_environment_variable('USER', name, status=status)
    if (status /= 0) name = 'unknown'
    hsh = int(z'CBF29CE484222325', int64)
    do i = 1, len_trim(name)
       hsh = ieor(hsh, int(iachar(name(i:i)), int64))*1099511628211_int64
    end do
    get_host_id = int(iand(ieor(hsh, ishft(hsh, -32)), 2147483647_int64), int32)
  end function get_host_id

  ! Initialise the global generator of the calling thread.
  !  rank        : MPI rank (0 if serial)
  !  custom_seed : fixed seed for reproducible runs; if absent a seed is taken
  !                from the clock (retrieve it with get_seed_used() and print it!)
  ! Under OpenMP call it inside the parallel region; the stream is then
  ! (host, rank, thread), all hashed into the 128-bit increment.
  subroutine init_random_numbers(rank, custom_seed)
    !$ use omp_lib, only: omp_get_thread_num
    integer, intent(in) :: rank
    integer(int64), intent(in), optional :: custom_seed
    integer :: values(8), tid
    integer(int64) :: base_seed, stream, cnt
    tid = 0
    !$ tid = omp_get_thread_num()
    if (present(custom_seed)) then
       base_seed = custom_seed
       stream = int(rank, int64)*65536_int64 + tid       ! reproducible: no host dependence
    else
       call date_and_time(values=values)
       call system_clock(cnt)
       base_seed = ieor(int(values(1), int64)*31622400000_int64 + int(values(2), int64)*2678400000_int64 &
                      + int(values(3), int64)*86400000_int64 + int(values(5), int64)*3600000_int64 &
                      + int(values(6), int64)*60000_int64 + int(values(7), int64)*1000_int64 &
                      + int(values(8), int64), cnt)
       stream = ieor(int(get_host_id(), int64)*4294967296_int64, int(rank, int64)*65536_int64 + tid)
    end if
    call rng_seed(global_rng, base_seed, stream)
    global_ready = .true.
  end subroutine init_random_numbers

  function get_seed_used() result(s)
    integer(int64) :: s
    s = global_rng%seed
  end function get_seed_used

  subroutine ensure_ready()
    if (.not. global_ready) call init_random_numbers(0, 1_int64)   ! deterministic default
  end subroutine ensure_ready

  function pcg_random() result(u)                   ! [0, 1)
    real(dp) :: u
    call ensure_ready(); u = rng_uniform(global_rng)
  end function pcg_random

  ! Uniform (0,1). idum < 0 reseeds with |idum| (Numerical-Recipes convention).
  function ran2(idum) result(u)
    integer, intent(inout), optional :: idum
    real(dp) :: u
    if (present(idum)) then
       if (idum < 0) then
          call rng_seed(global_rng, int(abs(idum), int64), 0_int64)
          global_ready = .true.; idum = 1
       end if
    end if
    call ensure_ready(); u = rng_uniform_open(global_rng)
  end function ran2

  function rnor(idum) result(g)
    integer, intent(inout), optional :: idum
    real(dp) :: g
    if (present(idum)) continue
    call ensure_ready(); g = rng_normal(global_rng)
  end function rnor

  function expdev(idum) result(e)
    integer, intent(inout), optional :: idum
    real(dp) :: e
    if (present(idum)) continue
    call ensure_ready(); e = rng_exponential(global_rng)
  end function expdev

  function power(idum, alpha, t0) result(x)
    real(dp), intent(in) :: alpha, t0
    integer, intent(inout), optional :: idum
    real(dp) :: x
    if (present(idum)) continue
    call ensure_ready(); x = rng_power(global_rng, alpha, t0)
  end function power

  function levy(idum, alpha, sigma, beta, mu) result(x)
    real(dp), intent(in) :: alpha, sigma, beta, mu
    integer, intent(inout), optional :: idum
    real(dp) :: x
    if (present(idum)) continue
    call ensure_ready(); x = rng_levy(global_rng, alpha, sigma, beta, mu)
  end function levy

end module random_numbers_mod
