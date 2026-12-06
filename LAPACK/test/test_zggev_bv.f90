! Test program for ZGGEV_BV: vector reverse-mode derivatives of complex generalized eigenvalues.
! VJP check per direction: Re(<Ad(idir,:,:), adir> + <Bd(idir,:,:), bdir>) = Re(sum conj(wd)*dlam) via FD

program test_zggev_bv
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  integer, parameter :: ndir = 2
  double precision, parameter :: h = 1.0d-7
  double precision, parameter :: tol = 1.0d-4

  interface
    subroutine zlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      complex*16, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4)
  complex*16 :: a(lda, n), b(ldb, n)
  complex*16 :: ad(ndir, lda, n), bd(ndir, ldb, n)
  complex*16 :: a_save(lda, n), b_save(ldb, n)
  complex*16 :: adir(lda, n), bdir(ldb, n)
  complex*16 :: alpha(n), alphad(ndir, n), beta(n), betad(ndir, n)
  complex*16 :: alpha_p(n), beta_p(n), alpha_m(n), beta_m(n)
  complex*16 :: vl(ldvl, n), vld(ndir, ldvl, n), vr(ldvr, n), vrd(ndir, ldvr, n)
  complex*16 :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(8*n), rworkd(8*n)

  complex*16 :: lam(n), lam_p(n), lam_m(n)
  complex*16 :: cval(1), lp, lm
  double precision :: vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, max_err
  logical :: pass

  pass = .true.

  iseed = (/2024, 1357, 2468, 913/)

  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)

  do j = 1, n
    do i = 1, n
      call zlarnv(2, iseed, 1, cval)
      a(i, j) = cval(1) * (0.3d0, 0.0d0)
    end do
  end do
  do i = 1, n
    a(i, i) = a(i, i) + dcmplx(dble(i) * 2.0d0, dble(i) * 0.5d0)
  end do

  do i = 1, n
    b(i, i) = (3.0d0, 0.0d0)
  end do
  do j = 1, n
    do i = j+1, n
      call zlarnv(2, iseed, 1, cval)
      b(i, j) = cval(1) * (0.1d0, 0.0d0)
      b(j, i) = conjg(b(i, j))
    end do
  end do

  do j = 1, n
    do i = 1, n
      call zlarnv(2, iseed, 1, cval)
      adir(i, j) = cval(1) * (0.2d0, 0.0d0)
      call zlarnv(2, iseed, 1, cval)
      bdir(i, j) = cval(1) * (0.1d0, 0.0d0)
    end do
  end do

  ! Generate adjoint seeds for each direction
  do idir = 1, ndir
    do i = 1, n
      call zlarnv(2, iseed, 1, cval)
      alphad(idir, i) = cval(1) * (0.5d0, 0.0d0)
      betad(idir, i) = (0.0d0, 0.0d0)
    end do
  end do

  a_save = a; b_save = b

  ! Workspace query
  allocate(work(1), workd(1))
  call zggev('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, -1, rwork, info)
  lwork = max(int(dble(work(1))), 2*n)
  deallocate(work, workd)
  allocate(work(lwork), workd(lwork))

  ! Zero eigenvector seeds
  vld = (0.0d0, 0.0d0); vrd = (0.0d0, 0.0d0)

  ! Analytical reverse mode (vector)
  a = a_save; b = b_save
  call zggev_bv('N', 'N', n, a, ad, lda, b, bd, ldb, &
                alpha, alphad, beta, betad, &
                vl, vld, ldvl, vr, vrd, ldvr, &
                work, workd, lwork, rwork, rworkd, info, ndir)
  if (info /= 0) then
    print *, 'FAIL: ZGGEV_BV info =', info
    stop 1
  end if

  ! Compute primal eigenvalues
  a = a_save; b = b_save
  call zggev('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, lwork, rwork, info)
  do i = 1, n
    if (abs(beta(i)) > 1.0d-15) then
      lam(i) = alpha(i) / beta(i)
    else
      lam(i) = (0.0d0, 0.0d0)
    end if
  end do

  ! FD eigenvalues: forward
  do j = 1, n
    do i = 1, n
      a(i, j) = a_save(i, j) + dcmplx(h, 0.0d0) * adir(i, j)
      b(i, j) = b_save(i, j) + dcmplx(h, 0.0d0) * bdir(i, j)
    end do
  end do
  call zggev('V', 'V', n, a, lda, b, ldb, alpha_p, beta_p, &
             vl_fd, ldvl, vr_fd, ldvr, work, lwork, rwork, info)
  do i = 1, n
    if (abs(beta_p(i)) > 1.0d-15) then
      lam_p(i) = alpha_p(i) / beta_p(i)
    else
      lam_p(i) = (0.0d0, 0.0d0)
    end if
  end do

  ! FD eigenvalues: backward
  do j = 1, n
    do i = 1, n
      a(i, j) = a_save(i, j) - dcmplx(h, 0.0d0) * adir(i, j)
      b(i, j) = b_save(i, j) - dcmplx(h, 0.0d0) * bdir(i, j)
    end do
  end do
  call zggev('V', 'V', n, a, lda, b, ldb, alpha_m, beta_m, &
             vl_fd, ldvl, vr_fd, ldvr, work, lwork, rwork, info)
  do i = 1, n
    if (abs(beta_m(i)) > 1.0d-15) then
      lam_m(i) = alpha_m(i) / beta_m(i)
    else
      lam_m(i) = (0.0d0, 0.0d0)
    end if
  end do

  call match_eigenvalues_z(n, lam, lam_p)
  call match_eigenvalues_z(n, lam, lam_m)

  max_err = 0.0d0

  do idir = 1, ndir
    ! LHS: Re(<Ad(idir,:,:), adir> + <Bd(idir,:,:), bdir>)
    vjp_ad = 0.0d0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + dble(conjg(ad(idir, i, j)) * adir(i, j)) &
                        + dble(conjg(bd(idir, i, j)) * bdir(i, j))
      end do
    end do

    ! RHS: Re(sum conj(alphad(idir,:)) * dlam) via central FD
    lp = (0.0d0, 0.0d0); lm = (0.0d0, 0.0d0)
    do i = 1, n
      lp = lp + conjg(alphad(idir, i)) * lam_p(i)
      lm = lm + conjg(alphad(idir, i)) * lam_m(i)
    end do
    vjp_fd = dble(lp - lm) / (2.0d0 * h)

    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_err / abs_ref

    print *, '  dir', idir, ': VJP analytical =', vjp_ad, '  VJP FD =', vjp_fd, '  rel_err =', rel_err
    max_err = max(max_err, rel_err)
  end do

  print *, 'Max rel error (all dirs):', max_err
  if (max_err > tol) then
    print *, 'FAIL: VJP mismatch'
    pass = .false.
  end if

  deallocate(work, workd)
  if (pass) then
    print *, 'PASS.'
  else
    print *, 'FAIL: See errors above.'
    stop 1
  end if

contains

  subroutine match_eigenvalues_z(nn, ref, fd)
    integer, intent(in) :: nn
    complex*16, intent(in) :: ref(nn)
    complex*16, intent(inout) :: fd(nn)
    integer :: ii, jj, best_j
    double precision :: dist, best_dist
    complex*16 :: tmp(nn)
    logical :: used(nn)

    used = .false.
    tmp = fd

    do ii = 1, nn
      best_dist = 1.0d30
      best_j = ii
      do jj = 1, nn
        if (used(jj)) cycle
        dist = abs(ref(ii) - tmp(jj))**2
        if (dist < best_dist) then
          best_dist = dist
          best_j = jj
        end if
      end do
      fd(ii) = tmp(best_j)
      used(best_j) = .true.
    end do
  end subroutine

end program test_zggev_bv
