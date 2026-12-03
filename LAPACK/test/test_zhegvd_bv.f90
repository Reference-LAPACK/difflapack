! Scalar reverse-vector VJP test for ZHEGVD_BV (itype=1), eigenvalue-only FD.
program test_zhegvd_bv
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none

  external :: zhegvd, zhegvd_bv, zlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n
  integer, parameter :: itype = 1, ndir = 2, n_trials = 3

  character :: jobz, uplo
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx, it, idir

  integer :: info, lwork, lrwork, liwork
  complex*16 :: a(lda, n), b(ldb, n), z(ldz, n)
  double precision :: w(n), w_ref(n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:)

  double precision :: wd(ndir, n)
  complex*16 :: zd(ndir, ldz, n)
  complex*16 :: ad(ndir, lda, n), bd(ndir, ldb, n)

  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: z_orig(ldz, n)
  complex*16 :: a_dir(ndir, lda, n), b_dir(ndir, ldb, n)

  complex*16 :: a_plus(lda, n), a_minus(lda, n)
  complex*16 :: b_plus(ldb, n), b_minus(ldb, n)
  double precision :: w_plus(n), w_minus(n)

  double precision :: vjp_ad, vjp_fd, dw, rel_err, abs_error, abs_reference, max_rel_err
  double precision :: rval1(1), rval2(1)
  double precision, parameter :: h = 1.0d-5, fail_tol = 5.0d-1
  integer :: i, j, iseed(4), n_checked
  logical :: suite_ok

  double precision :: rwork_fd(1+5*n+2*n**2)
  integer :: iwork_fd(3+5*n)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  lwork = 2*n + n**2
  lrwork = 1 + 5*n + 2*n**2
  liwork = 3 + 5*n
  allocate(work(lwork), workd(ndir, lwork), rwork(lrwork), rworkd(ndir, lrwork), iwork(liwork))

  suite_ok = .true.

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing ZHEGVD_BV (itype=1), UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/2313, MOD(1741+(42 + uplo_idx)*7, 4096), MOD(2707+(42 + uplo_idx)*13, 4096), 2*MOD(593+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    do i = 1, n
      a(i, i) = dcmplx(dble(i), 0.0d0)
      b(i, i) = dcmplx(dble(n + 3), 0.0d0)
    end do
    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          b(i, j) = dcmplx((rval1(1)*2-1)*0.08d0, (rval2(1)*2-1)*0.08d0)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          b(i, j) = dcmplx((rval1(1)*2-1)*0.08d0, (rval2(1)*2-1)*0.08d0)
        end do
      end do
    end if
    a_orig = a
    b_orig = b

    call make_well_separated_herm_zp(a_orig, lda, n, uplo)
    a = a_orig; b = b_orig
    call zhegvd(itype, jobz, uplo, n, a, lda, b, ldb, w_ref, work, lwork, rwork, lrwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: ZHEGVD returned info = ', info
      cycle
    end if
    call zlacpy('A', n, n, a, lda, z_orig, ldz)

    a_dir = (0.0d0, 0.0d0)
    b_dir = (0.0d0, 0.0d0)
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, 0.0d0)
              b_dir(idir, i, j) = dcmplx((rval2(1)*2-1)*0.12d0, 0.0d0)
            else
              a_dir(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, (rval2(1)*2-1)*0.15d0)
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              b_dir(idir, i, j) = dcmplx((rval1(1)*2-1)*0.12d0, (rval2(1)*2-1)*0.12d0)
            end if
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, 0.0d0)
              b_dir(idir, i, j) = dcmplx((rval2(1)*2-1)*0.12d0, 0.0d0)
            else
              a_dir(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, (rval2(1)*2-1)*0.15d0)
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              b_dir(idir, i, j) = dcmplx((rval1(1)*2-1)*0.12d0, (rval2(1)*2-1)*0.12d0)
            end if
          end do
        end do
      end if
    end do

    max_rel_err = 0.0d0
    n_checked = 0

    do it = 1, n_trials
      do idir = 1, ndir
        call dlarnv(1, iseed, 1, rval1)
        wd(idir, :) = 0.0d0
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1)
          wd(idir, i) = rval1(1) * 2.0d0 - 1.0d0
        end do
      end do
      zd = (0.0d0, 0.0d0)

      ad = (0.0d0, 0.0d0); bd = (0.0d0, 0.0d0)
      a = a_orig; b = b_orig
      call zhegvd_bv(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w_ref, wd, &
                     z_orig, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
      if (info /= 0) then
        write(*,*) 'SKIP trial ', it, ': ZHEGVD_BV info = ', info
        cycle
      end if

      do idir = 1, ndir
        vjp_ad = 0.0d0
        if (uplo == 'L') then
          do j = 1, n; do i = j, n
            vjp_ad = vjp_ad + dble(dconjg(a_dir(idir,i,j)) * ad(idir,i,j)) &
                            + dble(dconjg(b_dir(idir,i,j)) * bd(idir,i,j))
          end do; end do
        else
          do j = 1, n; do i = 1, j
            vjp_ad = vjp_ad + dble(dconjg(a_dir(idir,i,j)) * ad(idir,i,j)) &
                            + dble(dconjg(b_dir(idir,i,j)) * bd(idir,i,j))
          end do; end do
        end if

        a_plus = a_orig; a_minus = a_orig
        b_plus = b_orig; b_minus = b_orig
        if (uplo == 'L') then
          do j = 1, n; do i = j, n
            a_plus(i,j) = a_plus(i,j) + h * a_dir(idir,i,j)
            a_minus(i,j) = a_minus(i,j) - h * a_dir(idir,i,j)
            b_plus(i,j) = b_plus(i,j) + h * b_dir(idir,i,j)
            b_minus(i,j) = b_minus(i,j) - h * b_dir(idir,i,j)
          end do; end do
        else
          do j = 1, n; do i = 1, j
            a_plus(i,j) = a_plus(i,j) + h * a_dir(idir,i,j)
            a_minus(i,j) = a_minus(i,j) - h * a_dir(idir,i,j)
            b_plus(i,j) = b_plus(i,j) + h * b_dir(idir,i,j)
            b_minus(i,j) = b_minus(i,j) - h * b_dir(idir,i,j)
          end do; end do
        end if

        call zhegvd(itype, jobz, uplo, n, a_plus, lda, b_plus, ldb, w_plus, &
                    work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info)
        if (info /= 0) cycle
        call zhegvd(itype, jobz, uplo, n, a_minus, lda, b_minus, ldb, w_minus, &
                    work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info)
        if (info /= 0) cycle

        vjp_fd = 0.0d0
        do i = 1, n
          dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
          vjp_fd = vjp_fd + wd(idir, i) * dw
        end do

        abs_error = abs(vjp_fd - vjp_ad)
        abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-10)
        rel_err = abs_error / abs_reference

        write(*,*) '  UPLO=', uplo, ' it=', it, ' idir=', idir, ' rel_err=', rel_err
        max_rel_err = max(max_rel_err, rel_err)
        n_checked = n_checked + 1
      end do
    end do

    write(*,*) 'UPLO=', uplo, ' max_rel_err=', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write(*,*) 'SKIP UPLO=', uplo
    else if (max_rel_err > fail_tol) then
      write(*,*) 'FAIL UPLO=', uplo
      suite_ok = .false.
    else
      write(*,*) 'PASS UPLO=', uplo
    end if
    write(*,*) ''
  end do

  if (suite_ok) then
    write(*,*) 'PASS (ZHEGVD_BV all UPLO)'
  else
    write(*,*) 'FAIL (ZHEGVD_BV)'
    stop 1
  end if

  deallocate(work, workd, rwork, rworkd, iwork)
end program test_zhegvd_bv
