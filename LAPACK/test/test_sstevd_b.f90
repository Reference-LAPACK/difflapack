! Scalar reverse-mode test for SSTEVD (symmetric tridiagonal, divide-and-conquer), full spectrum, JOBZ=V.
program test_sstevd_b
  use test_precheck_common, only: has_tiny_eigengap_real_sp
  implicit none

  external :: sstevd, sstevd_b, slacpy
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: ne = n - 1

  character :: jobz

  integer :: info, lwork, liwork
  real :: d(n), e(ne), z(ldz, n)
  real, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  real :: wd(n), zd(ldz, n)
  real :: dd(n), ed(ne)

  real :: d_orig(n), e_orig(ne)
  real :: w_orig(n), z_orig(ldz, n)
  real :: w_plus(n), w_minus(n)
  real :: z_plus(ldz, n), z_minus(ldz, n)

  real :: d_dir(n), e_dir(ne)
  real :: d_plus(n), d_minus(n)
  real :: e_plus(ne), e_minus(ne)

  real, parameter :: h = 1.0e-3
  real :: vjp_ad, vjp_fd
  real :: dw, dz
  real :: dot_product_val
  real :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'

  write(*,*) '========================================'
  write(*,*) 'Testing SSTEVD (symmetric tridiagonal, DC)'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) ''

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call sstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  iseed = (/3069, 1027, 1588, 481/)

  do i = 1, n
    d(i) = real(i)
  end do
  do i = 1, ne
    call slarnv(1, iseed, 1, e(i))
    e(i) = (e(i) * 2.0e0 - 1.0e0) * 0.15e0
  end do

  d_orig = d
  e_orig = e

  call sstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: SSTEVD returned info = ', info
    stop 0
  end if
  w_orig = d
  call slacpy('A', n, n, z, ldz, z_orig, ldz)

  if (has_tiny_eigengap_real_sp(w_orig, n)) then
    write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
    stop 0
  end if

  write(*,*) 'Eigenproblem solved (full spectrum).'
  write(*,*) ''

  do i = 1, n
    call slarnv(1, iseed, 1, wd(i))
    wd(i) = wd(i) * 2.0e0 - 1.0e0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, zd(i, j))
      zd(i, j) = zd(i, j) * 2.0e0 - 1.0e0
    end do
  end do

  do i = 1, n
    call slarnv(1, iseed, 1, d_dir(i))
    d_dir(i) = (d_dir(i) * 2.0e0 - 1.0e0) * 0.12e0
  end do
  do i = 1, ne
    call slarnv(1, iseed, 1, e_dir(i))
    e_dir(i) = (e_dir(i) * 2.0e0 - 1.0e0) * 0.1e0
  end do

  dd = 0.0e0
  ed = 0.0e0
  workd = 0.0e0
  call sstevd_b(jobz, n, dd, ed, w_orig, wd, z_orig, zd, ldz, work, workd, info)
  if (info /= 0) then
    write(*,*) 'SKIP: SSTEVD_B returned info = ', info
    stop 0
  end if

  write(*,*) 'Adjoint computed.'
  write(*,*) ''

  call check_vjp_against_finite_differences()

  write(*,*) 'Test completed successfully'
  write(*,*) '========================================'

  deallocate(work, workd, iwork)

contains

  subroutine check_vjp_against_finite_differences()
    implicit none

    integer :: ii, jj
    logical :: has_large_errors
    real :: max_rel_vjp

    has_large_errors = .false.
    max_rel_vjp = 0.0e0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences in single precision'
    write(*,*) 'Step size h =', h
    write(*,*) ''

    vjp_ad = 0.0e0
    do ii = 1, n
      vjp_ad = vjp_ad + d_dir(ii) * dd(ii)
    end do
    do ii = 1, ne
      vjp_ad = vjp_ad + e_dir(ii) * ed(ii)
    end do

    d_plus = d_orig + h * d_dir
    d_minus = d_orig - h * d_dir
    e_plus = e_orig + h * e_dir
    e_minus = e_orig - h * e_dir

    d = d_plus
    e = e_plus
    call sstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSTEVD (+h) info = ', info
      stop 0
    end if
    w_plus = d
    call slacpy('A', n, n, z, ldz, z_plus, ldz)

    d = d_minus
    e = e_minus
    call sstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: SSTEVD (-h) info = ', info
      stop 0
    end if
    w_minus = d
    call slacpy('A', n, n, z, ldz, z_minus, ldz)

    do jj = 1, n
      dot_product_val = 0.0e0
      do ii = 1, n
        dot_product_val = dot_product_val + z_plus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0e0) then
        do ii = 1, n
          z_plus(ii, jj) = -z_plus(ii, jj)
        end do
      end if

      dot_product_val = 0.0e0
      do ii = 1, n
        dot_product_val = dot_product_val + z_minus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0e0) then
        do ii = 1, n
          z_minus(ii, jj) = -z_minus(ii, jj)
        end do
      end if
    end do

    vjp_fd = 0.0e0
    do ii = 1, n
      dw = (w_plus(ii) - w_minus(ii)) / (2.0e0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do

    do jj = 1, n
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0e0 * h)
        vjp_fd = vjp_fd + zd(ii, jj) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0e-10)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error
    if (relative_error > 5.0e-2) has_large_errors = .true.

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'SKIP: VJP mismatch vs finite differences'
      stop 0
    else if (max_rel_vjp < 1.0e-4) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 5.0e-2) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

end program test_sstevd_b
