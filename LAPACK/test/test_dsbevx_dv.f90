! Test program for DSBEVX vector forward mode (DSBEVX_DV)
! Symmetric band expert (range='I'). Validates vs central finite differences.
program test_dsbevx_dv
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none
  external :: dsbevx, dsbevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldq = n, ldz = n, ndir = 2
  integer, parameter :: il = 1, iu = n, lwork = 7*n
  character :: jobz, range, uplo
  integer :: info, m, idir, i, j, iseed(4), ifail(n), iwork(5*n)
  double precision :: ab(ldab, n), abd(ndir, ldab, n), q(ldq, n), qd(ndir, ldq, n)
  double precision :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, ldz, n)
  double precision :: work(lwork), workd(ndir, lwork)
  double precision :: vl, vu
  double precision :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: w_fwd(n), w_bwd(n), z_fwd(ldz, n), z_bwd(ldz, n)
  double precision :: work_fd(lwork)
  integer :: info_fd, m_fd, ifail_fd(n)
  double precision :: max_err_w, max_err_z, rel_err, central_diff, ad_result, dot_val
  logical :: has_large_errors

  jobz = 'V'
  range = 'I'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  iseed = (/1443, 232, 1266, 3999/)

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

  call dsbevx_dv(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, vl, vu, il, iu, 0.0d0, m, &
    w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  if (info /= 0 .or. m < 1) then
    write(*,*) 'FAIL: DSBEVX_DV returned info = ', info, ' m = ', m
    stop 1
  end if

  do idir = 1, ndir
    has_large_errors = .false.
    max_err_w = 0.0d0
    max_err_z = 0.0d0
    ab_plus = ab_orig + 1.0d-6 * abd_dir(idir, 1:ldab, 1:n)
    call dsbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q, ldq, vl, vu, il, iu, 0.0d0, m_fd, &
      w_fwd, z_fwd, ldz, work_fd, iwork, ifail_fd, info_fd)
    if (info_fd /= 0 .or. m_fd /= m) then
      write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd, ' m = ', m_fd
      stop 1
    end if
    ab_minus = ab_orig - 1.0d-6 * abd_dir(idir, 1:ldab, 1:n)
    call dsbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q, ldq, vl, vu, il, iu, 0.0d0, m_fd, &
      w_bwd, z_bwd, ldz, work_fd, iwork, ifail_fd, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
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
      if (rel_err > 1.0d-1) has_large_errors = .true.
    end do
    do j = 1, m
      do i = 1, n
        central_diff = (z_fwd(i,j) - z_bwd(i,j)) / (2.0 * 1.0d-6)
        ad_result = zd(idir, i, j)
        if (abs(ad_result) < 1.0d-8) cycle
        rel_err = abs(central_diff - ad_result) / max(abs(ad_result), 1.0d-10)
        max_err_z = max(max_err_z, rel_err)
        if (rel_err > 1.0d-1) has_large_errors = .true.
      end do
    end do
    if (has_large_errors) then
      write(*,*) 'FAIL: idir=', idir, ' large errors'
      stop 1
    end if
  end do

  write(*,*) 'Max rel error (W):', max_err_w; write(*,*) 'Max rel error (Z):', max_err_z
  if (has_large_errors) then; write(*,*) 'FAIL'; stop 1; else; write(*,*) 'PASS'; end if
end program test_dsbevx_dv
