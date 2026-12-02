! Test program for ZHEGVD vector forward mode (ZHEGVD_DV)
program test_zhegvd_dv
  use test_precheck_common, only: make_well_separated_herm_zp
  implicit none
  external :: zhegvd, zhegvd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ndir = 2
  integer :: itype, info, idir, i, j, lwork, lrwork, liwork, iseed(4)
  character :: jobz, uplo
  complex*16 :: a(lda, n), b(ldb, n)
  double precision :: w(n)
  complex*16 :: ad(ndir, n, lda), bd(ndir, n, ldb)
  double precision :: wd(ndir, n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:)
  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: ad_dir(ndir, n, lda), bd_dir(ndir, n, ldb)
  complex*16 :: a_plus(lda, n), b_plus(ldb, n)
  complex*16 :: a_minus(lda, n), b_minus(ldb, n)
  double precision :: w_fwd(n), w_bwd(n)
  integer :: info_fd
  double precision :: max_err_w, rel_err, central_diff, ad_result
  double precision :: rval1(1), rval2(1)
  double precision, parameter :: h = 1.0d-6
  logical :: has_large_errors
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  double precision :: rwork_fd(1+5*n+2*n**2)
  integer :: iwork_fd(3+5*n)

  itype = 1
  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  lwork = 2*n + n**2
  lrwork = 1 + 5*n + 2*n**2
  liwork = 3 + 5*n
  allocate(work(lwork), workd(ndir, lwork), rwork(lrwork), rworkd(ndir, lrwork), iwork(liwork))

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing ZHEGVD_DV, UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/691, MOD(3204+(42 + uplo_idx)*7, 4096), MOD(3961+(42 + uplo_idx)*13, 4096), 2*MOD(1713+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = dcmplx(1.0d0 * i, 0.0d0)
            b(i, j) = dcmplx(1.0d0 * i + 0.5d0, 0.0d0)
          else
            a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            b(i, j) = dcmplx((rval1(1)*2-1)*0.01d0, (rval2(1)*2-1)*0.01d0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = dcmplx(1.0d0 * i, 0.0d0)
            b(i, j) = dcmplx(1.0d0 * i + 0.5d0, 0.0d0)
          else
            a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            b(i, j) = dcmplx((rval1(1)*2-1)*0.01d0, (rval2(1)*2-1)*0.01d0)
          end if
        end do
      end do
    end if
    a_orig = a
    b_orig = b

    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              ad(idir, i, j) = dcmplx(rval1(1)*2-1, 0.0d0)
              call dlarnv(1, iseed, 1, rval1)
              bd(idir, i, j) = dcmplx(rval1(1)*2-1, 0.0d0)
            else
              ad(idir, i, j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
              ad(idir, j, i) = dconjg(ad(idir, i, j))
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              bd(idir, i, j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
              bd(idir, j, i) = dconjg(bd(idir, i, j))
            end if
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              ad(idir, i, j) = dcmplx(rval1(1)*2-1, 0.0d0)
              call dlarnv(1, iseed, 1, rval1)
              bd(idir, i, j) = dcmplx(rval1(1)*2-1, 0.0d0)
            else
              ad(idir, i, j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
              ad(idir, j, i) = dconjg(ad(idir, i, j))
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              bd(idir, i, j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
              bd(idir, j, i) = dconjg(bd(idir, i, j))
            end if
          end do
        end do
      end if
    end do
    ad_dir = ad
    bd_dir = bd

    call make_well_separated_herm_zp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    call zhegvd_dv(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                   work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
    if (info /= 0) then
      write(*,*) 'FAIL: ZHEGVD_DV returned info = ', info
      stop 1
    end if

    do idir = 1, ndir
      has_large_errors = .false.
      max_err_w = 0.0d0

      a_plus = a_orig
      b_plus = b_orig
      a_minus = a_orig
      b_minus = b_orig
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            a_plus(i, j) = a_plus(i, j) + h * ad_dir(idir, i, j)
            b_plus(i, j) = b_plus(i, j) + h * bd_dir(idir, i, j)
            a_minus(i, j) = a_minus(i, j) - h * ad_dir(idir, i, j)
            b_minus(i, j) = b_minus(i, j) - h * bd_dir(idir, i, j)
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            a_plus(i, j) = a_plus(i, j) + h * ad_dir(idir, i, j)
            b_plus(i, j) = b_plus(i, j) + h * bd_dir(idir, i, j)
            a_minus(i, j) = a_minus(i, j) - h * ad_dir(idir, i, j)
            b_minus(i, j) = b_minus(i, j) - h * bd_dir(idir, i, j)
          end do
        end do
      end if

      call zhegvd(itype, jobz, uplo, n, a_plus, lda, b_plus, ldb, w_fwd, &
                  work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Forward perturbation info = ', info_fd
        stop 1
      end if
      call zhegvd(itype, jobz, uplo, n, a_minus, lda, b_minus, ldb, w_bwd, &
                  work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Backward perturbation info = ', info_fd
        stop 1
      end if

      do i = 1, n
        central_diff = (w_fwd(i) - w_bwd(i)) / (2.0d0 * h)
        ad_result = wd(idir, i)
        if (abs(ad_result) < 1.0d-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_err_w = max(max_err_w, rel_err)
        if (rel_err > 1.0d-2) has_large_errors = .true.
      end do

      write(*,*) 'idir=', idir, ' max_err_w=', max_err_w
      if (has_large_errors) then
        write(*,*) 'FAIL: Large errors for idir=', idir
        stop 1
      end if
    end do
  end do

  write(*,'(1x,a)') 'PASS: ZHEGVD_DV agrees with finite differences'
  deallocate(work, workd, rwork, rworkd, iwork)
end program test_zhegvd_dv
