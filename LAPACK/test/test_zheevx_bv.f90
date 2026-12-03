! ZHEEVX reverse_vector: strict (n_trials, w_b/z_b, n_checked, RNG sync); no STOP.
program test_zheevx_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp, make_well_separated_herm_zp
  implicit none

  external :: zheevx, zheevx_bv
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
  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3

  character :: jobz, range, uplo
  character :: jobz_values(2), range_values(3), uplo_values(2)
  integer :: jobz_idx, range_idx, uplo_idx

  integer :: info, m, lwork
  integer :: idir, it, n_checked
  integer :: il, iu
  double precision :: vl, vu, abstol

  complex*16 :: a(lda, n), z(ldz, n)
  double precision :: w(n)
  complex*16, allocatable :: work(:)
  complex*16, allocatable :: workd_bv(:, :)
  double precision :: rwork(lrwork), rworkd_bv(ndir, lrwork)
  integer :: iwork(liwork)
  integer :: ifail(n)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)
  complex*16 :: ad(lda, n)
  complex*16 :: ad_bv(ndir, lda, n)
  double precision :: wd_mv(ndir, n)
  complex*16 :: zd_mv(ndir, ldz, n)

  double precision :: w_orig(n)
  complex*16 :: z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)

  complex*16 :: a_orig(lda, n), a_dir(lda, n)
  complex*16 :: a_dir_full(ndir, lda, n)
  complex*16 :: a_plus(lda, n), a_minus(lda, n)

  double precision :: h
  double precision :: vjp_ad, vjp_fd
  double precision :: dw
  complex*16 :: dz
  double precision :: abs_error, abs_reference, relative_error
  double precision :: max_rel_err
  double precision, parameter :: fail_tol = 1.0d-4
  logical :: fd_ok, suite_all, uplo_pass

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
  allocate(work(lwork), workd_bv(ndir, lwork))

  h = 1.0d-6

  suite_all = .true.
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
        uplo_pass = .false.

    write (*, *) '========================================'
    write (*, *) 'Testing ZHEEVX reverse_vector JOBZ=', jobz, ' RANGE=', range, ' UPLO=', uplo
    write (*, *) '========================================'
    write (*, *) 'Matrix size: ', n
    write (*, *) 'Directions (ndir): ', ndir
    write (*, *) ''

    iseed = (/1822, MOD(3449+(42 + uplo_idx)*7, 4096), MOD(777+(42 + uplo_idx)*13, 4096), 2*MOD(1865+(42 + uplo_idx)*19, 2048)+1/)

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
      write (*, *) 'SKIP UPLO=', uplo, ': ZHEEVX primal info = ', info
    else if (m /= n) then
      write (*, *) 'SKIP UPLO=', uplo, ': ZHEEVX primal m/=n', m
    else if (has_tiny_eigengap_real_dp(w_orig, m)) then
      write (*, *) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else

    if (jobz == 'N') then
      a = a_orig
      wd_mv = 0.0d0
      zd_mv = (0.0d0, 0.0d0)
      call zheevx_bv(jobz, range, uplo, n, a, ad_bv, lda, vl, vu, il, iu, abstol, m, w, wd_mv, z, zd_mv, ldz, &
           work, workd_bv, lwork, rwork, rworkd_bv, iwork, ifail, info, ndir)
      if (info /= -1) then
        write (*, *) 'FAIL: expected ZHEEVX_BV info=-1 for JOBZ=N, got ', info
        stop 1
      end if
      uplo_pass = .true.
      write (*, *) 'PASS (expected reject): JOBZ=N'
      write (*, *) ''
    else

    write (*, *) 'Number of eigenvalues found: ', m
    write (*, *) ''

    ! Legacy drew wd and full zd before building directions; same RNG draws, now stored for trial 1.
    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1), rval2(1))
      end do
    end do

    a_dir_full = (0.0d0, 0.0d0)
    do idir = 1, ndir
      do j = 1, n
        if (uplo == 'L') then
          do i = j, n
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir_full(idir, i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, 0.0d0)
            else
              a_dir_full(idir, i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
            end if
          end do
        else
          do i = 1, j
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir_full(idir, i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, 0.0d0)
            else
              a_dir_full(idir, i, j) = dcmplx((rval1(1) * 2.0d0 - 1.0d0) * 0.2d0, (rval2(1) * 2.0d0 - 1.0d0) * 0.2d0)
            end if
          end do
        end if
      end do
    end do

    max_rel_err = 0.0d0
    n_checked = 0
    do it = 1, n_trials
      if (it == 1) then
        do i = 1, n
          wd(i) = wd(i) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            zd(i, j) = dcmplx(2.0d0 * real(zd(i, j)) - 1.0d0, 2.0d0 * aimag(zd(i, j)) - 1.0d0)
          end do
        end do
      else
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
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do

      a = a_orig
      work = (0.0d0, 0.0d0)
      workd_bv = (0.0d0, 0.0d0)
      rwork = 0.0d0
      rworkd_bv = 0.0d0
      iwork = 0
      ifail = 0
      call zheevx_bv(jobz, range, uplo, n, a, ad_bv, lda, vl, vu, il, iu, abstol, m, w, wd_mv, z_orig, zd_mv, ldz, &
           work, workd_bv, lwork, rwork, rworkd_bv, iwork, ifail, info, ndir)
      if (info /= 0 .or. m /= n) cycle

      do idir = 1, ndir
        a_dir(:, :) = a_dir_full(idir, :, :)
        ad(:, :) = ad_bv(idir, :, :)

        call check_vjp_against_finite_differences(fd_ok, relative_error)
        if (.not. fd_ok) cycle
        max_rel_err = max(max_rel_err, relative_error)
        write (*, *) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', relative_error
        n_checked = n_checked + 1
      end do
    end do

    write (*, *) 'UPLO=', uplo, ' max relative error =', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write (*, *) 'SKIP UPLO=', uplo, ': no successful FD checks'
    else if (max_rel_err > fail_tol) then
      write (*, *) 'FAIL UPLO=', uplo, ': VJP vs FD mismatch'
    else
      uplo_pass = .true.
      write (*, *) 'PASS UPLO=', uplo
    end if
    end if
    write (*, *) ''

    end if

    if (.not. uplo_pass) suite_all = .false.
      end do
    end do
  end do

  if (suite_all) then
    write (*, *) 'PASS (ZHEEVX reverse_vector, all option cases)'
  else
    write (*, *) 'SUITE_NOT_OK (ZHEEVX reverse_vector)'
  end if

  deallocate(work, workd_bv)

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

  subroutine check_vjp_against_finite_differences(ok, rel_out)
    implicit none
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out

    integer :: ii, jj

    ok = .false.
    rel_out = 0.0d0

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
    if (info /= 0) return

    a = a_minus
    call zheevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, m, w_minus, z_minus, ldz, work, lwork, rwork, iwork, ifail, info)
    if (info /= 0) return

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

    if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    rel_out = relative_error
    ok = .true.

  end subroutine check_vjp_against_finite_differences

end program test_zheevx_bv
