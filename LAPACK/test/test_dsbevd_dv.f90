! Test program for DSBEVD vector forward mode (DSBEVD_DV)
! Symmetric band (divide-and-conquer). Validates vs central finite differences.
program test_dsbevd_dv
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbevd, dsbevd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ndir = 2
  integer, parameter :: lwork = 1 + 5*n + 2*n*n, liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: info, idir, i, j, iseed(4)
  double precision :: ab(ldab, n), abd(ndir, ldab, n), w(n), wd(ndir, n), z(ldz, n), zd(ndir, ldz, n)
  double precision :: work(lwork), workd(ndir, lwork)
  integer :: iwork(liwork)
  double precision :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  double precision :: work_fd(lwork)
  integer :: info_fd
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  logical :: has_large_errors

  jobz = 'V'
  uplo = 'L'
  iseed = (/1020, 1411, 1738, 1669/)

  ab = 0.0d0
  do j = 1, n
    do i = 1, min(ldab, 1 + n - j)
      call dlarnv(1, iseed, 1, ab(i, j))
      ab(i, j) = (ab(i, j) * 2.0d0 - 1.0d0) * 0.1
    end do
    if (1 <= ldab) ab(1, j) = 1.0d0 * j
  end do
  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, abd(idir, i, j))
        abd(idir, i, j) = abd(idir, i, j) * 2.0d0 - 1.0d0
      end do
    end do
  end do
  ab_orig = ab
  call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)
  abd_dir = abd
  ab = ab_orig

  call dsbevd_dv(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: DSBEVD_DV returned info = ', info
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    max_err_z = 0.0d0
    ab_plus = ab_orig + 1.0d-6 * abd_dir(idir, 1:ldab, 1:n)
    call dsbevd(jobz, uplo, n, kd, ab_plus, ldab, w_fwd, z_fwd, ldz, work_fd, lwork, iwork, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if
    ab_minus = ab_orig - 1.0d-6 * abd_dir(idir, 1:ldab, 1:n)
    call dsbevd(jobz, uplo, n, kd, ab_minus, ldab, w_bwd, z_bwd, ldz, work_fd, lwork, iwork, liwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
      stop 1
    end if
    do j = 1, n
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
    do i = 1, n
      central_diff = (w_fwd(i) - w_bwd(i)) / (2.0 * 1.0d-6)
      ad_result = wd(idir, i)
      if (abs(ad_result) < 1.0d-8) cycle
      rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
      max_err_w = max(max_err_w, rel_err)
      if (rel_err > 1.0d-3) has_large_errors = .true.
    end do
    do j = 1, n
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
      write(*,*) 'FAIL: Large errors detected'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z
    
  if (has_large_errors) then
  write(*,*) 'FAIL: Large errors detected'
  else
  write(*,*) 'PASS: Derivatives are accurate'
  end if
end program test_dsbevd_dv
