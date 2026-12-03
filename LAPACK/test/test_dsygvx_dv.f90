! Test program for DSYGVX vector forward mode (DSYGVX_DV)
! Generalized symmetric expert (range='I'). Validates vs central finite differences.
program test_dsygvx_dv
  use test_precheck_common, only: make_well_separated_sym_dp
  implicit none
  external :: dsygvx, dsygvx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n, ndir = 2
  integer, parameter :: il = 1, iu = n, lwork = 8*n
  integer :: itype, info, m, idir, i, j, iseed(4), iwork(5*n), ifail(n)
  character :: jobz, range, uplo
  double precision :: a(lda, n), b(ldb, n), w(n), wd(ndir, n), z(ldz, n), zd(ndir, ldz, n)
  double precision :: ad(ndir, lda, n), bd(ndir, ldb, n)
  double precision :: work(lwork), workd(ndir, lwork)
  double precision :: vl, vu
  double precision :: a_orig(lda, n), b_orig(ldb, n), ad_dir(ndir, lda, n), bd_dir(ndir, ldb, n)
  double precision :: a_plus(lda, n), b_plus(ldb, n), w_fwd(n), z_fwd(ldz, n)
  double precision :: a_minus(lda, n), b_minus(ldb, n), w_bwd(n), z_bwd(ldz, n)
  double precision :: work_fd(lwork)
  integer :: info_fd, m_fd, ifail_fd(n)
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  logical :: has_large_errors

  itype = 1
  jobz = 'V'
  range = 'I'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  iseed = (/130, 2651, 3839, 2793/)

  do j = 1, n
    do i = j, n
      call dlarnv(1, iseed, 1, a(i, j))
      a(i, j) = (a(i, j) * 2.0d0 - 1.0d0) * 0.1
      if (i == j) a(i, j) = 1.0d0 * i
      a(j, i) = a(i, j)
    end do
  end do
  do j = 1, n
    do i = j, n
      call dlarnv(1, iseed, 1, b(i, j))
      b(i, j) = (b(i, j) * 2.0d0 - 1.0d0) * 0.01
      if (i == j) b(i, j) = 1.0d0 * i + 0.5
      b(j, i) = b(i, j)
    end do
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = j, n
        call dlarnv(1, iseed, 1, ad(idir, i, j))
        ad(idir, i, j) = ad(idir, i, j) * 2.0d0 - 1.0d0
        ad(idir, j, i) = ad(idir, i, j)
      end do
    end do
    do j = 1, n
      do i = j, n
        call dlarnv(1, iseed, 1, bd(idir, i, j))
        bd(idir, i, j) = bd(idir, i, j) * 2.0d0 - 1.0d0
        bd(idir, j, i) = bd(idir, i, j)
      end do
    end do
  end do
  a_orig = a
  call make_well_separated_sym_dp(a_orig, lda, n, uplo)
  b_orig = b
  ad_dir = ad
  bd_dir = bd
  a = a_orig
  b = b_orig

  call dsygvx_dv(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, 0.0d0, m, &
    w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < 1) then
    write(*,*) 'FAIL: DSYGVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    max_err_z = 0.0d0
    a_plus = a_orig + 1.0d-6 * ad_dir(idir, 1:lda, 1:n)
    b_plus = b_orig + 1.0d-6 * bd_dir(idir, 1:ldb, 1:n)
    do j = 1, n
      do i = j + 1, n
        a_plus(j, i) = a_plus(i, j)
        b_plus(j, i) = b_plus(i, j)
      end do
    end do
    call dsygvx(itype, jobz, range, uplo, n, a_plus, lda, b_plus, ldb, vl, vu, il, iu, 0.0d0, m_fd, &
      w_fwd, z_fwd, ldz, work_fd, lwork, iwork, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd /= m) then
      write(*,*) 'FAIL: Forward perturbation info = ', info_fd, ' m = ', m_fd
      stop 1
    end if
    a_minus = a_orig - 1.0d-6 * ad_dir(idir, 1:lda, 1:n)
    b_minus = b_orig - 1.0d-6 * bd_dir(idir, 1:ldb, 1:n)
    do j = 1, n
      do i = j + 1, n
        a_minus(j, i) = a_minus(i, j)
        b_minus(j, i) = b_minus(i, j)
      end do
    end do
    call dsygvx(itype, jobz, range, uplo, n, a_minus, lda, b_minus, ldb, vl, vu, il, iu, 0.0d0, m_fd, &
      w_bwd, z_bwd, ldz, work_fd, lwork, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation info = ', info_fd
      stop 1
    end if
    do j = 1, m
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + z_fwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0d0) z_fwd(1:n,j) = -z_fwd(1:n,j)
      dot_val = 0.0d0
      do i = 1, n
        dot_val = dot_val + z_bwd(i,j) * z(i,j)
      end do
      if (dot_val < 0.0d0) z_bwd(1:n,j) = -z_bwd(1:n,j)
    end do
    do i = 1, m
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0d-6)
      ad_result = wd(idir, i)
      if (abs(ad_result) < 1.0d-8) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-3) has_large_errors = .true.
    end do
    do j = 1, m
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0d-6)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0d-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 1.0d-2) has_large_errors = .true.
      end do
    end do
    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors'
      stop 1
    end if
  end do

  write(*,'(1x,a)') 'PASS: DSYGVX_DV agrees with finite differences'

  write (*, '(1x,a,es22.14)') 'Max rel err (W): ', max_err_w
  write (*, '(1x,a,es22.14)') 'Max rel err (Z): ', max_err_z

end program test_dsygvx_dv
