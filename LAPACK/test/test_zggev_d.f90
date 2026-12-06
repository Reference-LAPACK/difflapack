! Test program for ZGGEV_D: forward-mode derivatives of complex generalized eigenvalues.

program test_zggev_d
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  double precision, parameter :: h = 1.0d-7
  double precision, parameter :: tol_ev = 1.0d-4

  interface
    subroutine zlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      complex*16, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, iseed(4)
  complex*16 :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  complex*16 :: a_save(lda, n), b_save(ldb, n)
  complex*16 :: alpha(n), alphad(n), beta(n), betad(n)
  complex*16 :: alpha_p(n), beta_p(n), alpha_m(n), beta_m(n)
  complex*16 :: vl(ldvl, n), vld(ldvl, n), vr(ldvr, n), vrd(ldvr, n)
  complex*16 :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  complex*16, allocatable :: work(:)
  double precision :: rwork(8*n), rworkd(8*n)

  complex*16 :: lam(n), lam_p(n), lam_m(n)
  complex*16 :: cval(1), fd_val
  double precision :: rel_err, ref_val, max_err
  logical :: pass

  pass = .true.
  allocate(work(1))

  iseed = (/2024, 1357, 2468, 913/)

  a = (0.0d0, 0.0d0); b = (0.0d0, 0.0d0)
  ad = (0.0d0, 0.0d0); bd = (0.0d0, 0.0d0)

  ! Generate complex A with well-separated eigenvalues
  do j = 1, n
    do i = 1, n
      call zlarnv(2, iseed, 1, cval)
      a(i, j) = cval(1) * (0.3d0, 0.0d0)
    end do
  end do
  do i = 1, n
    a(i, i) = a(i, i) + dcmplx(dble(i) * 2.0d0, dble(i) * 0.5d0)
  end do

  ! Generate HPD B (B = 3I + small hermitian)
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

  ! Generate perturbation directions
  do j = 1, n
    do i = 1, n
      call zlarnv(2, iseed, 1, cval)
      ad(i, j) = cval(1) * (0.2d0, 0.0d0)
      call zlarnv(2, iseed, 1, cval)
      bd(i, j) = cval(1) * (0.1d0, 0.0d0)
    end do
  end do

  a_save = a; b_save = b

  ! Workspace query
  call zggev('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, -1, rwork, info)
  lwork = max(int(dble(work(1))), 2*n)
  deallocate(work); allocate(work(lwork))

  ! Analytical derivatives
  a = a_save; b = b_save
  call zggev_d('V', 'V', n, a, ad, lda, b, bd, ldb, &
               alpha, alphad, beta, betad, &
               vl, vld, ldvl, vr, vrd, ldvr, &
               work, lwork, rwork, rworkd, info)
  if (info /= 0) then
    print *, 'FAIL: ZGGEV_D info =', info
    stop 1
  end if

  ! Compute eigenvalues
  do i = 1, n
    if (abs(beta(i)) > 1.0d-15) then
      lam(i) = alpha(i) / beta(i)
    else
      lam(i) = (0.0d0, 0.0d0)
    end if
  end do

  ! Forward FD
  do j = 1, n
    do i = 1, n
      a(i, j) = a_save(i, j) + dcmplx(h, 0.0d0) * ad(i, j)
      b(i, j) = b_save(i, j) + dcmplx(h, 0.0d0) * bd(i, j)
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

  ! Backward FD
  do j = 1, n
    do i = 1, n
      a(i, j) = a_save(i, j) - dcmplx(h, 0.0d0) * ad(i, j)
      b(i, j) = b_save(i, j) - dcmplx(h, 0.0d0) * bd(i, j)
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

  ! Match FD eigenvalues to primal
  call match_eigenvalues_z(n, lam, lam_p)
  call match_eigenvalues_z(n, lam, lam_m)

  ! Compare central FD vs analytical
  max_err = 0.0d0
  do i = 1, n
    fd_val = (lam_p(i) - lam_m(i)) / dcmplx(2.0d0 * h, 0.0d0)

    ref_val = max(abs(alphad(i)), abs(fd_val), 1.0d-12)
    rel_err = abs(alphad(i) - fd_val) / ref_val
    max_err = max(max_err, rel_err)
  end do

  print *, 'Max rel error (dλ vs FD):', max_err
  if (max_err > tol_ev) then
    print *, 'FAIL: eigenvalue derivative error too large'
    pass = .false.
  end if

  deallocate(work)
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

end program test_zggev_d
