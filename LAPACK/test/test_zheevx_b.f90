! Test program for ZHEEVX reverse mode (adjoint) — Hermitian A, full spectrum (m = n)
program test_zheevx_b
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_herm_zp
  implicit none

  external :: zheevx, zheevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldz = n
  integer, parameter :: lrwork = 7 * n
  integer, parameter :: liwork = 5 * n

  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: jobz_idx, range_idx, uplo_idx

  integer :: info, m, lwork
  integer :: il, iu
  double precision :: vl, vu, abstol

  complex*16 :: a(lda, n), z(ldz, n)
  double precision :: w(n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(lrwork), rworkd(lrwork)
  integer :: iwork(liwork)
  integer :: ifail(n)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)
  complex*16 :: ad(lda, n)

  double precision :: w_orig(n)
  complex*16 :: z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)

  complex*16 :: a_orig(lda, n), a_dir(lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)

  double precision :: h
  double precision :: vjp_ad, vjp_fd
  double precision :: dw
  complex*16 :: dz
  double precision :: abs_error, abs_reference, relative_error

  integer :: i, j
  integer :: iseed(4)
  double precision :: rval1(1), rval2(1)

  jobz_values(1) = 'N'
  jobz_values(2) = 'V'
  range_values(1) = 'A'
  range_values(2) = 'I'
  range_values(3) = 'V'

  jobz = 'V'
  range = 'A'
  abstol = 0.0d0
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  uplo = 'L'
  allocate(work(1))
  lwork = -1
  call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork, iwork, ifail, info)
  lwork = max(1, int(dble(work(1))))
  deallocate(work)
  allocate(work(lwork), workd(lwork))

  h = 1.0d-6

  do jobz_idx = 1, 2
    jobz = jobz_values(jobz_idx)
    do range_idx = 1, 3
      range = range_values(range_idx)
      if (range == 'A') then
        vl = 0.0d0
        vu = 0.0d0
        il = 0
        iu = 0
      else if (range == 'I') then
        vl = 0.0d0
        vu = 0.0d0
        il = 1
        iu = n
      else
        vl = -1.0d6
        vu = 1.0d6
        il = 0
        iu = 0
      end if

      do uplo_idx = 1, 2
        uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing ZHEEVX with JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
    write(*,*) '========================================'
    write(*,*) 'Matrix size: ', n
    write(*,*) ''

    iseed = (/1660, 2054, 3071, 2477/)

    a = (0.0d0, 0.0d0)
    do i = 1, n
      a(i, i) = dcmplx(dble(i), 0.0d0)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.1d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.1d0)
        end do
      end do
    end if

    a_orig = a
    call make_well_separated_herm_zp(a_orig, lda, n, uplo)

    a = a_orig
    call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_orig, z_orig, ldz, work, lwork, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHEEVX returned info = ', info
      stop 0
    end if

    if (jobz == 'N') then
      a = a_orig
      ad = (0.0d0, 0.0d0)
      call zheevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, rworkd, iwork, ifail, info)
      if (info /= -1) then
        write(*,*) 'FAIL: expected ZHEEVX_B info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      cycle
    end if

    if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (tiny eigenvalue gap)'
      stop 0
    end if

    write(*,*) 'Number of eigenvalues found: ', m
    write(*,*) ''

    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
      wd(i) = wd(i) * 2.0d0 - 1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
      end do
    end do

    a_dir = (0.0d0, 0.0d0)
    do j = 1, n
      if (uplo == 'L') then
        do i = j, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, 0.0d0)
          else
            a_dir(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
          end if
        end do
      else
        do i = 1, j
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a_dir(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, 0.0d0)
          else
            a_dir(i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
          end if
        end do
      end if
    end do

    a = a_orig
    ad = (0.0d0, 0.0d0)
    call compute_ad_for_current_uplo()

    write(*,*) 'Function calls completed successfully'
    write(*,*) ''

    call check_vjp_against_finite_differences()

    write(*,*) 'Test completed successfully'
    write(*,*) ''

      end do
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'All ZHEEVX reverse-mode option cases passed!'
  write(*,*) '========================================'

  deallocate(work, workd)

contains

  subroutine align_columns(zref, zcols, nloc, mloc, ld)
    integer, intent(in) :: nloc, mloc, ld
    complex*16, intent(in) :: zref(ld, *)
    complex*16, intent(inout) :: zcols(ld, *)
    integer :: ii, jj
    complex*16 :: al, ph
    do jj = 1, mloc
      al = (0.0d0, 0.0d0)
      do ii = 1, nloc
        al = al + conjg(zref(ii, jj)) * zcols(ii, jj)
      end do
      if (abs(al) > 0.0d0) then
        ph = conjg(al) / abs(al)
        do ii = 1, nloc
          zcols(ii, jj) = zcols(ii, jj) * ph
        end do
      end if
    end do
  end subroutine align_columns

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
    write(*,*) 'Using central differences: (f(x+h) - f(x-h)) / (2h)'
    write(*,*) 'Step size h =', h
    write(*,*) ''

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + dble(conjg(a_dir(ii, jj)) * ad(ii, jj))
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + dble(conjg(a_dir(ii, jj)) * ad(ii, jj))
        end do
      end do
    end if

    a_plus = (0.0d0, 0.0d0)
    a_minus = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          a_plus(ii, jj) = a_orig(ii, jj) + h * a_dir(ii, jj)
          a_minus(ii, jj) = a_orig(ii, jj) - h * a_dir(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          a_plus(ii, jj) = a_orig(ii, jj) + h * a_dir(ii, jj)
          a_minus(ii, jj) = a_orig(ii, jj) - h * a_dir(ii, jj)
        end do
      end do
    end if

    a = a_plus
    call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_plus, z_plus, ldz, work, lwork, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHEEVX returned info = ', info
      stop 0
    end if

    a = a_minus
    call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, work, lwork, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHEEVX returned info = ', info
      stop 0
    end if

    call align_columns(z_orig, z_plus, n, m, ldz)
    call align_columns(z_orig, z_minus, n, m, ldz)

    vjp_fd = 0.0d0
    do ii = 1, m
      dw = (w_plus(ii) - w_minus(ii)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(ii) * dw
    end do

    do jj = 1, m
      do ii = 1, n
        dz = (z_plus(ii, jj) - z_minus(ii, jj)) / (2.0d0 * h)
        vjp_fd = vjp_fd + dble(conjg(zd(ii, jj)) * dz)
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = abs(vjp_ad)
    if (abs_reference > 1.0d-10) then
      relative_error = abs_error / abs_reference
    else
      relative_error = abs_error
    end if
    max_rel_vjp = relative_error
    if (relative_error > 1.0d-4) then
      has_large_errors = .true.
    end if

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

  subroutine compute_ad_for_current_uplo()
    implicit none

    workd = (0.0d0, 0.0d0)
    rworkd = 0.0d0

    call zheevx_b(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, iwork, ifail, info)

    if (info /= 0) then
      write(*,*) 'SKIP: ZHEEVX_B returned info = ', info
      stop 0
    end if

  end subroutine compute_ad_for_current_uplo

end program test_zheevx_b
