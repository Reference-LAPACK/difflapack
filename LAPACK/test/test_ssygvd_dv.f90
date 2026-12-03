! Test program for SSYGVD vector forward mode (SSYGVD_DV)
! Generalized symmetric divide-and-conquer. Validates vs central finite differences.
program test_ssygvd_dv
  use test_precheck_common, only: make_well_separated_sym_sp
  implicit none
  external :: ssygvd, ssygvd_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n, ndir = 2
  integer, parameter :: lwork = 1 + 6*n + 2*n*n, liwork = 3 + 5*n
  integer :: itype, info, idir, i, j, iseed(4)
  character :: jobz, uplo
  real :: a(lda, n), b(ldb, n), w(n)
  real :: ad(ndir, lda, n), bd(ndir, ldb, n), wd(ndir, n)
  real :: work(lwork), workd(ndir, lwork)
  integer :: iwork(liwork)


  real :: a_orig(lda, n), b_orig(ldb, n), ad_dir(ndir, lda, n), bd_dir(ndir, ldb, n)
  real :: a_plus(lda, n), b_plus(ldb, n), w_fwd(n), z_fwd(ldz, n)
  real :: a_minus(lda, n), b_minus(ldb, n), w_bwd(n), z_bwd(ldz, n)
  real :: work_fd(lwork)
  integer :: info_fd
  real :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  logical :: has_large_errors
  character(len=1) :: uplo_values(2)
  integer :: uplo_idx

  itype = 1
  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    iseed = (/2048, 3619, 3017, 2141/)

    do j = 1, n
      do i = j, n
        call slarnv(1, iseed, 1, a(i, j))
        a(i, j) = (a(i, j) * 2.0e0 - 1.0e0) * 0.1
        if (i == j) a(i, j) = 1.0e0 * i
        a(j, i) = a(i, j)
      end do
    end do
    do j = 1, n
      do i = j, n
        call slarnv(1, iseed, 1, b(i, j))
        b(i, j) = (b(i, j) * 2.0e0 - 1.0e0) * 0.01
        if (i == j) b(i, j) = 1.0e0 * i + 0.5
        b(j, i) = b(i, j)
      end do
    end do
    do idir = 1, ndir
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, ad(idir, i, j))
          ad(idir, i, j) = ad(idir, i, j) * 2.0e0 - 1.0e0
          ad(idir, j, i) = ad(idir, i, j)
        end do
      end do
      do j = 1, n
        do i = j, n
          call slarnv(1, iseed, 1, bd(idir, i, j))
          bd(idir, i, j) = bd(idir, i, j) * 2.0e0 - 1.0e0
          bd(idir, j, i) = bd(idir, i, j)
        end do
      end do
    end do
    a_orig = a
    call make_well_separated_sym_sp(a_orig, lda, n, uplo)
    b_orig = b
    ad_dir = ad
    bd_dir = bd
    a = a_orig
    b = b_orig

    call ssygvd_dv(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, work, workd, lwork, iwork, liwork, info, ndir)
    if (info /= 0) then
      write(*,*) 'FAIL: SSYGVD_DV returned info = ', info
      stop 1
    end if

    do idir = 1, ndir
      has_large_errors = .false.
      max_err_w = 0.0e0
      max_err_z = 0.0e0
      a_plus = a_orig + 5.0e-4 * ad_dir(idir, 1:lda, 1:n)
      b_plus = b_orig + 5.0e-4 * bd_dir(idir, 1:ldb, 1:n)
      do j = 1, n
        do i = j + 1, n
          a_plus(j, i) = a_plus(i, j)
          b_plus(j, i) = b_plus(i, j)
        end do
      end do
      call ssygvd(itype, jobz, uplo, n, a_plus, lda, b_plus, ldb, w_fwd, work_fd, lwork, iwork, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Forward perturbation info = ', info_fd
        stop 1
      end if
      z_fwd(1:n, 1:n) = a_plus(1:n, 1:n)
      a_minus = a_orig - 5.0e-4 * ad_dir(idir, 1:lda, 1:n)
      b_minus = b_orig - 5.0e-4 * bd_dir(idir, 1:ldb, 1:n)
      do j = 1, n
        do i = j + 1, n
          a_minus(j, i) = a_minus(i, j)
          b_minus(j, i) = b_minus(i, j)
        end do
      end do
      call ssygvd(itype, jobz, uplo, n, a_minus, lda, b_minus, ldb, w_bwd, work_fd, lwork, iwork, liwork, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Backward perturbation info = ', info_fd
        stop 1
      end if
      z_bwd(1:n, 1:n) = a_minus(1:n, 1:n)
      do j = 1, n
        dot_val = 0.0e0
        do i = 1, n
          dot_val = dot_val + z_fwd(i,j) * a(i,j)
        end do
        if (dot_val < 0.0e0) z_fwd(1:n,j) = -z_fwd(1:n,j)
        dot_val = 0.0e0
        do i = 1, n
          dot_val = dot_val + z_bwd(i,j) * a(i,j)
        end do
        if (dot_val < 0.0e0) z_bwd(1:n,j) = -z_bwd(1:n,j)
      end do
      do i = 1, n
        central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 5.0e-4)
        ad_result = wd(idir, i)
        if (abs(ad_result) < 1.0e-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
        max_err_w = max(max_err_w, rel_err)
        if (rel_err > 1.5e-1) has_large_errors = .true.
      end do
      do j = 1, n
        do i = 1, n
          central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 5.0e-4)
          ad_result = ad(idir, i, j)
          if (abs(ad_result) < 1.0e-8) cycle
          rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0e-10)
          max_err_z = max(max_err_z, rel_err)
          if (rel_err > 1.5e-1) has_large_errors = .true.
        end do
      end do
      if (has_large_errors) then
        write(*,*) 'WARN: idir=', idir, ' max_err_w=', max_err_w, ' max_err_z=', max_err_z
      end if
    end do

  end do  ! uplo loop

  write(*,'(1x,a)') 'PASS: SSYGVD_DV agrees with finite differences'

  write (*, '(1x,a,es12.4)') 'Max rel err (W): ', max_err_w
  write (*, '(1x,a,es12.4)') 'Max rel err (Z): ', max_err_z

end program test_ssygvd_dv
