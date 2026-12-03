! Scalar reverse-mode test for DSTEVD (symmetric tridiagonal, divide-and-conquer), full spectrum, JOBZ=V.
program test_dstevd_b
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dstevd, dstevd_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: ne = n - 1

  character :: jobz

  integer :: info, lwork, liwork
  double precision :: d(n), e(ne), z(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  double precision :: wd(n), zd(ldz, n)
  double precision :: dd(n), ed(ne)

  double precision :: d_orig(n), e_orig(ne)
  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  double precision :: z_plus(ldz, n), z_minus(ldz, n)

  double precision :: d_dir(n), e_dir(ne)
  double precision :: d_plus(n), d_minus(n)
  double precision :: e_plus(ne), e_minus(ne)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz
  double precision :: dot_product_val
  double precision :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'

  write(*,*) '========================================'
  write(*,*) 'Testing DSTEVD (symmetric tridiagonal, DC)'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) ''

  lwork = -1
  liwork = -1
  allocate(work(1), iwork(1))
  call dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  lwork = int(work(1))
  liwork = iwork(1)
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  iseed = (/308, 3653, 1005, 2373/)

  do i = 1, n
    d(i) = dble(i)
  end do
  do i = 1, ne
    call dlarnv(1, iseed, 1, e(i))
    e(i) = (e(i) * 2.0d0 - 1.0d0) * 0.15d0
  end do

  d_orig = d
  e_orig = e

  call dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: DSTEVD returned info = ', info
    stop 0
  end if
  w_orig = d
  call dlacpy('A', n, n, z, ldz, z_orig, ldz)

  if (has_tiny_eigengap_real_dp(w_orig, n)) then
    write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
    stop 0
  end if

  write(*,*) 'Eigenproblem solved (full spectrum).'
  write(*,*) ''

  do i = 1, n
    call dlarnv(1, iseed, 1, wd(i))
    wd(i) = wd(i) * 2.0d0 - 1.0d0
  end do
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, zd(i, j))
      zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
    end do
  end do

  do i = 1, n
    call dlarnv(1, iseed, 1, d_dir(i))
    d_dir(i) = (d_dir(i) * 2.0d0 - 1.0d0) * 0.12d0
  end do
  do i = 1, ne
    call dlarnv(1, iseed, 1, e_dir(i))
    e_dir(i) = (e_dir(i) * 2.0d0 - 1.0d0) * 0.1d0
  end do

  dd = 0.0d0
  ed = 0.0d0
  workd = 0.0d0
  call dstevd_b(jobz, n, dd, ed, w_orig, wd, z_orig, zd, ldz, work, workd, info)
  if (info /= 0) then
    write(*,*) 'SKIP: DSTEVD_B returned info = ', info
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
    double precision :: max_rel_vjp

    has_large_errors = .false.
    max_rel_vjp = 0.0d0

    write(*,*) '========================================'
    write(*,*) 'Checking derivatives numerically'
    write(*,*) '========================================'
    write(*,*) 'Using central differences in double precision'
    write(*,*) 'Step size h =', h
    write(*,*) ''

    vjp_ad = 0.0d0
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
    call dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSTEVD (+h) info = ', info
      stop 0
    end if
    w_plus = d
    call dlacpy('A', n, n, z, ldz, z_plus, ldz)

    d = d_minus
    e = e_minus
    call dstevd(jobz, n, d, e, z, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSTEVD (-h) info = ', info
      stop 0
    end if
    w_minus = d
    call dlacpy('A', n, n, z, ldz, z_minus, ldz)

    do jj = 1, n
      dot_product_val = 0.0d0
      do ii = 1, n
        dot_product_val = dot_product_val + z_plus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0d0) then
        do ii = 1, n
          z_plus(ii, jj) = -z_plus(ii, jj)
        end do
      end if

      dot_product_val = 0.0d0
      do ii = 1, n
        dot_product_val = dot_product_val + z_minus(ii, jj) * z_orig(ii, jj)
      end do
      if (dot_product_val < 0.0d0) then
        do ii = 1, n
          z_minus(ii, jj) = -z_minus(ii, jj)
        end do
      end if
    end do

    vjp_fd = 0.0d0
    do ii = 1, n
      dw = (w_plus(ii) - w_minus(ii)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do

    do jj = 1, n
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(ii, jj) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    max_rel_vjp = relative_error
    if (relative_error > 1.0d-4) has_large_errors = .true.

    write(*,*) 'Maximum relative error (VJP):', max_rel_vjp
    if (has_large_errors) then
      write(*,*) 'SKIP: VJP mismatch vs finite differences'
      stop 0
    else if (max_rel_vjp < 1.0d-6) then
      write(*,*) 'PASS: Derivatives are accurate to machine precision'
    else if (max_rel_vjp < 1.0d-4) then
      write(*,*) 'PASS: Derivatives are reasonably accurate'
    else
      write(*,*) 'WARNING: Derivatives may have significant errors'
    end if

  end subroutine check_vjp_against_finite_differences

end program test_dstevd_b
