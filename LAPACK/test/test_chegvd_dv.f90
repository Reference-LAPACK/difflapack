! Test program for CHEGVD vector forward mode (CHEGVD_DV)
program test_chegvd_dv
  use test_precheck_common, only: make_well_separated_herm_cp
  implicit none
  external :: chegvd, chegvd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ndir = 2
  integer :: itype, info, idir, i, j, lwork, lrwork, liwork, iseed(4)
  character :: jobz, uplo
  complex :: a(lda, n), b(ldb, n)
  real :: w(n)
  complex :: ad(ndir, n, lda), bd(ndir, n, ldb)
  real :: wd(ndir, n)
  complex, allocatable :: work(:), workd(:,:)
  real, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:)
  complex :: a_orig(lda, n), b_orig(ldb, n)
  complex :: ad_dir(ndir, n, lda), bd_dir(ndir, n, ldb)
  complex :: a_plus(lda, n), b_plus(ldb, n)
  complex :: a_minus(lda, n), b_minus(ldb, n)
  real :: w_fwd(n), w_bwd(n)
  integer :: info_fd
  real :: max_err_w, rel_err, central_diff, ad_result
  real :: rval1(1), rval2(1)
  real, parameter :: h = 1.0E-3
  logical :: has_large_errors
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx
  real :: rwork_fd(1+5*n+2*n**2)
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
    write(*,*) 'Testing CHEGVD_DV, UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/2526, MOD(505+(42 + uplo_idx)*7, 4096), MOD(2913+(42 + uplo_idx)*13, 4096), 2*MOD(1846+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0E0, 0.0E0)
    b = (0.0E0, 0.0E0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = cmplx(1.0E0 * i, 0.0E0)
            b(i, j) = cmplx(1.0E0 * i + 0.5E0, 0.0E0)
          else
            a(i, j) = cmplx((rval1(1)*2-1)*0.1E0, (rval2(1)*2-1)*0.1E0)
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            b(i, j) = cmplx((rval1(1)*2-1)*0.01E0, (rval2(1)*2-1)*0.01E0)
          end if
        end do
      end do
    else
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rval1)
          call slarnv(1, iseed, 1, rval2)
          if (i == j) then
            a(i, j) = cmplx(1.0E0 * i, 0.0E0)
            b(i, j) = cmplx(1.0E0 * i + 0.5E0, 0.0E0)
          else
            a(i, j) = cmplx((rval1(1)*2-1)*0.1E0, (rval2(1)*2-1)*0.1E0)
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            b(i, j) = cmplx((rval1(1)*2-1)*0.01E0, (rval2(1)*2-1)*0.01E0)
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
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            if (i == j) then
              ad(idir, i, j) = cmplx(rval1(1)*2-1, 0.0E0)
              call slarnv(1, iseed, 1, rval1)
              bd(idir, i, j) = cmplx(rval1(1)*2-1, 0.0E0)
            else
              ad(idir, i, j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
              ad(idir, j, i) = conjg(ad(idir, i, j))
              call slarnv(1, iseed, 1, rval1)
              call slarnv(1, iseed, 1, rval2)
              bd(idir, i, j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
              bd(idir, j, i) = conjg(bd(idir, i, j))
            end if
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            call slarnv(1, iseed, 1, rval1)
            call slarnv(1, iseed, 1, rval2)
            if (i == j) then
              ad(idir, i, j) = cmplx(rval1(1)*2-1, 0.0E0)
              call slarnv(1, iseed, 1, rval1)
              bd(idir, i, j) = cmplx(rval1(1)*2-1, 0.0E0)
            else
              ad(idir, i, j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
              ad(idir, j, i) = conjg(ad(idir, i, j))
              call slarnv(1, iseed, 1, rval1)
              call slarnv(1, iseed, 1, rval2)
              bd(idir, i, j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
              bd(idir, j, i) = conjg(bd(idir, i, j))
            end if
          end do
        end do
      end if
    end do
    ad_dir = ad
    bd_dir = bd

    call make_well_separated_herm_cp(a_orig, lda, n, uplo)
    a = a_orig
    b = b_orig
    call chegvd_dv(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                   work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
    if (info /= 0) then
      write(*,*) 'FAIL: CHEGVD_DV returned info = ', info
      stop 1
    end if

    do idir = 1, ndir
      has_large_errors = .false.
      max_err_w = 0.0E0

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

      call chegvd(itype, jobz, uplo, n, a_plus, lda, b_plus, ldb, w_fwd, &
                  work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Forward perturbation info = ', info_fd
        stop 1
      end if
      call chegvd(itype, jobz, uplo, n, a_minus, lda, b_minus, ldb, w_bwd, &
                  work, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Backward perturbation info = ', info_fd
        stop 1
      end if

      do i = 1, n
        central_diff = (w_fwd(i) - w_bwd(i)) / (2.0E0 * h)
        ad_result = wd(idir, i)
        if (abs(ad_result) < 1.0E-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0E-10)
        max_err_w = max(max_err_w, rel_err)
        if (rel_err > 5.0E-1) has_large_errors = .true.
      end do

      write(*,*) 'idir=', idir, ' max_err_w=', max_err_w
      if (has_large_errors) then
        write(*,*) 'FAIL: Large errors for idir=', idir
        stop 1
      end if
    end do
  end do

  write(*,'(1x,a)') 'PASS: CHEGVD_DV agrees with finite differences'
  deallocate(work, workd, rwork, rworkd, iwork)
end program test_chegvd_dv
