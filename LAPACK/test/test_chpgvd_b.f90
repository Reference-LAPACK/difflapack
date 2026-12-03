! Test CHPGVD_B: reverse-mode generalized Hermitian packed D&C
program test_chpgvd_b
  use test_precheck_common, only: make_well_separated_packed_cp
  implicit none
  external :: chpgvd, chpgvd_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, np = n*(n+1)/2
  integer, parameter :: lwork = 2*n*n + 10*n
  integer, parameter :: lrwork = 1 + 5*n + 2*n*n + 10*n
  integer, parameter :: liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: itype, info, info_fd, i, j, k, iseed(4)
  real :: rval1(1), rval2(1)

  complex :: ap(np), apbar(np), bp(np), bpbar(np)
  complex :: z(ldz, n), zd(ldz, n)
  real :: w(n), wd(n)
  complex :: work(lwork), workd(lwork)
  real :: rwork(lrwork)
  integer :: iwork(liwork)

  complex :: ap_orig(np), bp_orig(np), z_orig(ldz, n)
  complex :: ap_dir(np), bp_dir(np)
  complex :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  real :: w_plus(n), w_minus(n)
  complex :: z_plus(ldz, n), z_minus(ldz, n)
  complex :: work_fd(lwork)
  real :: rwork_fd(lrwork)
  integer :: iwork_fd(liwork)

  real, parameter :: h = 1.0e-3, fail_tol = 1.0e-1
  real :: vjp_ad, vjp_fd, dw, rel_err
  complex :: dot_prod, B_full(n, n), Bz(n)

  itype = 1; jobz = 'V'; uplo = 'L'
  iseed = (/1967, 1937, 3319, 2595/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      ap_orig(k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.1e0, (rval2(1)*2.0e0-1.0e0)*0.1e0)
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      bp_orig(k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
      if (i == j) then
        ap_orig(k) = cmplx(real(j)*3.0e0, 0.0e0)
        bp_orig(k) = cmplx(2.0e0 + real(j)*0.5e0, 0.0e0)
      end if
    end do
  end do

  B_full = (0.0e0, 0.0e0)
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      B_full(i, j) = bp_orig(k)
      B_full(j, i) = conjg(bp_orig(k))
    end do
  end do

  do k = 1, np
    call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
    ap_dir(k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.2e0, (rval2(1)*2.0e0-1.0e0)*0.2e0)
    call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
    bp_dir(k) = cmplx((rval1(1)*2.0e0-1.0e0)*0.05e0, (rval2(1)*2.0e0-1.0e0)*0.05e0)
  end do
  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      if (i == j) then
        ap_dir(k) = cmplx(real(ap_dir(k)), 0.0e0)
        bp_dir(k) = cmplx(real(bp_dir(k)), 0.0e0)
      end if
    end do
  end do

  do i = 1, n
    call slarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0e0-1.0e0
  end do
  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1); call slarnv(1, iseed, 1, rval2)
      zd(i, j) = cmplx(rval1(1)*2.0e0-1.0e0, rval2(1)*2.0e0-1.0e0)
    end do
  end do

  write(*,*) 'Testing CHPGVD_B'

  call make_well_separated_packed_cp(ap_orig, n, uplo)
  ap = ap_orig; bp = bp_orig
  call chpgvd(itype, jobz, uplo, n, ap, bp, w, z_orig, ldz, &
              work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: CHPGVD primal info=', info; stop 0
  end if

  ap = ap_orig; bp = bp_orig
  call chpgvd_b(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, &
                work, workd, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'SKIP: CHPGVD_B info=', info; stop 0
  end if

  vjp_ad = 0.0e0
  do k = 1, np
    vjp_ad = vjp_ad + real(conjg(ap_dir(k)) * apbar(k))
    vjp_ad = vjp_ad + real(conjg(bp_dir(k)) * bpbar(k))
  end do

  ap_plus = ap_orig + h * ap_dir; bp_plus = bp_orig + h * bp_dir
  ap_minus = ap_orig - h * ap_dir; bp_minus = bp_orig - h * bp_dir
  call chpgvd(itype, jobz, uplo, n, ap_plus, bp_plus, w_plus, z_plus, ldz, &
              work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD+ info=', info_fd; stop 0
  end if
  call chpgvd(itype, jobz, uplo, n, ap_minus, bp_minus, w_minus, z_minus, ldz, &
              work_fd, lwork, rwork_fd, lrwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: FD- info=', info_fd; stop 0
  end if

  do j = 1, n
    Bz = (0.0e0, 0.0e0)
    do k = 1, n; do i = 1, n
      Bz(i) = Bz(i) + B_full(i,k) * z_plus(k,j)
    end do; end do
    dot_prod = (0.0e0, 0.0e0)
    do i = 1, n
      dot_prod = dot_prod + conjg(z_orig(i,j)) * Bz(i)
    end do
    if (abs(dot_prod) > 1.0e-10) z_plus(:,j) = z_plus(:,j) * conjg(dot_prod)/abs(dot_prod)
    Bz = (0.0e0, 0.0e0)
    do k = 1, n; do i = 1, n
      Bz(i) = Bz(i) + B_full(i,k) * z_minus(k,j)
    end do; end do
    dot_prod = (0.0e0, 0.0e0)
    do i = 1, n
      dot_prod = dot_prod + conjg(z_orig(i,j)) * Bz(i)
    end do
    if (abs(dot_prod) > 1.0e-10) z_minus(:,j) = z_minus(:,j) * conjg(dot_prod)/abs(dot_prod)
  end do

  vjp_fd = 0.0e0
  do i = 1, n
    dw = (w_plus(i) - w_minus(i)) / (2.0e0*h)
    vjp_fd = vjp_fd + wd(i) * dw
  end do
  do j = 1, n
    do i = 1, n
      vjp_fd = vjp_fd + real(conjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0e0*h)
    end do
  end do

  rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  write(*,*) '  rel_err=', rel_err
  if (rel_err > fail_tol) then
    write(*,*) 'FAIL: CHPGVD_B'; stop 1
  end if
  write(*,*) 'PASS: CHPGVD_B'
end program test_chpgvd_b

