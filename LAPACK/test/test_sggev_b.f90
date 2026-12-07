! Test program for SGGEV_B: reverse-mode derivatives of generalized eigenvalues.
! VJP dot-product check: <Ad, dA> + <Bd, dB> = sum_i (wd_r * dlam_r + wd_i * dlam_i)

program test_sggev_b
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  real, parameter :: h = 1.0e-3
  real, parameter :: tol = 5.0e-2

  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, icase, iseed(4)
  real :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  real :: a_save(lda, n), b_save(ldb, n)
  real :: adir(lda, n), bdir(ldb, n)
  real :: alphar(n), alphard(n), alphai(n), alphaid(n)
  real :: beta(n), betad(n)
  real :: vl(ldvl, n), vld(ldvl, n), vr(ldvr, n), vrd(ldvr, n)
  real, allocatable :: work(:), workd(:)

  real :: alphar_p(n), alphai_p(n), beta_p(n)
  real :: alphar_m(n), alphai_m(n), beta_m(n)
  real :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  real :: lam_r(n), lam_i(n), lam_r_p(n), lam_i_p(n), lam_r_m(n), lam_i_m(n)

  real :: rval(1), vjp_ad, vjp_fd, lp, lm
  real :: abs_err, abs_ref, rel_err
  logical :: pass

  pass = .true.

  ! Workspace query
  allocate(work(1), workd(1))
  call sggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
             vl, ldvl, vr, ldvr, work, -1, info)
  lwork = max(int(work(1)), 8*n)
  deallocate(work, workd)
  allocate(work(lwork), workd(lwork))

  do icase = 1, 2
    if (icase == 1) then
      print *, 'Case 1: real eigenvalues'
    else
      print *, 'Case 2: complex eigenvalue pairs'
    end if

    iseed = (/2024, MOD(1357+(500+icase)*7, 4096), &
              MOD(2468+(500+icase)*13, 4096), &
              2*MOD(913+(500+icase)*19, 2048)+1/)

    a = 0.0; b = 0.0

    ! Generate A
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5) * 0.3
      end do
    end do
    do i = 1, n
      a(i, i) = a(i, i) + real(i) * 3.0
    end do

    if (icase == 2) then
      a(1, 2) = a(1, 2) + 3.0
      a(2, 1) = a(2, 1) - 3.0
      a(3, 4) = a(3, 4) + 2.0
      a(4, 3) = a(4, 3) - 2.0
    end if

    ! Generate SPD B
    do i = 1, n
      b(i, i) = 3.0
    end do
    do j = 1, n
      do i = j, n
        call slarnv(1, iseed, 1, rval)
        b(i, j) = b(i, j) + (rval(1) - 0.5) * 0.2
        b(j, i) = b(i, j)
      end do
    end do

    ! Generate perturbation directions for FD
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        adir(i, j) = (rval(1) - 0.5) * 0.5
        call slarnv(1, iseed, 1, rval)
        bdir(i, j) = (rval(1) - 0.5) * 0.3
      end do
    end do

    a_save = a; b_save = b

    ! Run primal to discover complex pairs before setting seeds
    a = a_save; b = b_save
    call sggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
               vl, ldvl, vr, ldvr, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: SGGEV primal info =', info
      stop 1
    end if

    ! Generate adjoint seeds, enforcing conjugacy for complex pairs
    i = 1
    do while (i <= n)
      call slarnv(1, iseed, 1, rval)
      alphard(i) = (rval(1) - 0.5) * 0.5
      call slarnv(1, iseed, 1, rval)
      alphaid(i) = (rval(1) - 0.5) * 0.5
      betad(i) = 0.0
      if (i < n .and. abs(alphai(i)) > 1.0e-4) then
        alphard(i+1) = alphard(i)
        alphaid(i+1) = -alphaid(i)
        betad(i+1) = 0.0
        i = i + 2
      else
        alphaid(i) = 0.0
        i = i + 1
      end if
    end do

    ! Zero eigenvector seeds (eigenvalue-only adjoint)
    vld = 0.0; vrd = 0.0

    ! Analytical reverse mode
    a = a_save; b = b_save
    call sggev_b('N', 'N', n, a, ad, lda, b, bd, ldb, &
                 alphar, alphard, alphai, alphaid, beta, betad, &
                 vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: SGGEV_B info =', info, ' icase =', icase
      stop 1
    end if

    ! LHS: <Ad, adir> + <Bd, bdir>
    vjp_ad = 0.0
    do j = 1, n
      do i = 1, n
        vjp_ad = vjp_ad + ad(i, j) * adir(i, j) + bd(i, j) * bdir(i, j)
      end do
    end do

    ! Compute eigenvalues for base problem
    a = a_save; b = b_save
    call sggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
               vl, ldvl, vr, ldvr, work, lwork, info)
    do i = 1, n
      if (abs(beta(i)) > 1.0e-10) then
        lam_r(i) = alphar(i) / beta(i)
        lam_i(i) = alphai(i) / beta(i)
      else
        lam_r(i) = 0.0; lam_i(i) = 0.0
      end if
    end do

    ! Forward FD: (A + h*adir, B + h*bdir)
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) + h * adir(i, j)
        b(i, j) = b_save(i, j) + h * bdir(i, j)
      end do
    end do
    call sggev('V', 'V', n, a, lda, b, ldb, alphar_p, alphai_p, beta_p, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, info)
    do i = 1, n
      if (abs(beta_p(i)) > 1.0e-10) then
        lam_r_p(i) = alphar_p(i) / beta_p(i)
        lam_i_p(i) = alphai_p(i) / beta_p(i)
      else
        lam_r_p(i) = 0.0; lam_i_p(i) = 0.0
      end if
    end do

    ! Backward FD: (A - h*adir, B - h*bdir)
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) - h * adir(i, j)
        b(i, j) = b_save(i, j) - h * bdir(i, j)
      end do
    end do
    call sggev('V', 'V', n, a, lda, b, ldb, alphar_m, alphai_m, beta_m, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, info)
    do i = 1, n
      if (abs(beta_m(i)) > 1.0e-10) then
        lam_r_m(i) = alphar_m(i) / beta_m(i)
        lam_i_m(i) = alphai_m(i) / beta_m(i)
      else
        lam_r_m(i) = 0.0; lam_i_m(i) = 0.0
      end if
    end do

    ! Match FD eigenvalues to primal
    call match_eigenvalues(n, lam_r, lam_i, lam_r_p, lam_i_p)
    call match_eigenvalues(n, lam_r, lam_i, lam_r_m, lam_i_m)

    ! RHS: sum_i (λ̄_r * dλ_r + λ̄_i * dλ_i) via central FD
    lp = 0.0; lm = 0.0
    do i = 1, n
      lp = lp + alphard(i) * lam_r_p(i) + alphaid(i) * lam_i_p(i)
      lm = lm + alphard(i) * lam_r_m(i) + alphaid(i) * lam_i_m(i)
    end do
    vjp_fd = (lp - lm) / (2.0 * h)

    abs_err = abs(vjp_fd - vjp_ad)
    abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-6)
    rel_err = abs_err / abs_ref

    print *, 'VJP analytical:', vjp_ad
    print *, 'VJP FD:       ', vjp_fd
    print *, 'Rel error:    ', rel_err
    if (rel_err > tol) then
      print *, 'FAIL: VJP mismatch icase =', icase
      pass = .false.
    end if
    print *, ''
  end do

  deallocate(work, workd)
  if (pass) then
    print *, 'PASS.'
  else
    print *, 'FAIL: See errors above.'
    stop 1
  end if

contains

  subroutine match_eigenvalues(nn, ref_r, ref_i, fd_r, fd_i)
    integer, intent(in) :: nn
    real, intent(in) :: ref_r(nn), ref_i(nn)
    real, intent(inout) :: fd_r(nn), fd_i(nn)
    integer :: ii, jj, best_j
    real :: dist, best_dist
    real :: tmp_r(nn), tmp_i(nn)
    logical :: used(nn)

    used = .false.
    tmp_r = fd_r; tmp_i = fd_i

    do ii = 1, nn
      best_dist = 1.0e30
      best_j = ii
      do jj = 1, nn
        if (used(jj)) cycle
        dist = (ref_r(ii) - tmp_r(jj))**2 + (ref_i(ii) - tmp_i(jj))**2
        if (dist < best_dist) then
          best_dist = dist
          best_j = jj
        end if
      end do
      fd_r(ii) = tmp_r(best_j)
      fd_i(ii) = tmp_i(best_j)
      used(best_j) = .true.
    end do
  end subroutine

end program test_sggev_b
