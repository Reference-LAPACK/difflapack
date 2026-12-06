! Test program for DGGEV_BV: vector reverse-mode derivatives of generalized eigenvalues.
! VJP check per direction: <Ad(idir,:,:), adir> + <Bd(idir,:,:), bdir> = FD of sum_i(wd*dlam)

program test_dggev_bv
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  integer, parameter :: ndir = 2
  double precision, parameter :: h = 1.0d-7
  double precision, parameter :: tol = 1.0d-4

  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, icase, idir, iseed(4)
  double precision :: a(lda, n), b(ldb, n)
  double precision :: ad(ndir, lda, n), bd(ndir, ldb, n)
  double precision :: a_save(lda, n), b_save(ldb, n)
  double precision :: adir(lda, n), bdir(ldb, n)
  double precision :: alphar(n), alphard(ndir, n), alphai(n), alphaid(ndir, n)
  double precision :: beta(n), betad(ndir, n)
  double precision :: vl(ldvl, n), vld(ndir, ldvl, n), vr(ldvr, n), vrd(ndir, ldvr, n)
  double precision, allocatable :: work(:), workd(:)

  double precision :: alphar_p(n), alphai_p(n), beta_p(n)
  double precision :: alphar_m(n), alphai_m(n), beta_m(n)
  double precision :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  double precision :: lam_r(n), lam_i(n), lam_r_p(n), lam_i_p(n), lam_r_m(n), lam_i_m(n)

  double precision :: rval(1), vjp_ad, lp, lm, vjp_fd
  double precision :: abs_err, abs_ref, rel_err, max_err
  logical :: pass

  pass = .true.

  allocate(work(1), workd(1))
  call dggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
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

    iseed = (/2024, MOD(1357+(600+icase)*7, 4096), &
              MOD(2468+(600+icase)*13, 4096), &
              2*MOD(913+(600+icase)*19, 2048)+1/)

    a = 0.0d0; b = 0.0d0

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5d0) * 0.3d0
      end do
    end do
    do i = 1, n
      a(i, i) = a(i, i) + dble(i) * 2.0d0
    end do

    if (icase == 2) then
      a(1, 2) = a(1, 2) + 3.0d0
      a(2, 1) = a(2, 1) - 3.0d0
      a(3, 4) = a(3, 4) + 2.0d0
      a(4, 3) = a(4, 3) - 2.0d0
    end if

    do i = 1, n
      b(i, i) = 3.0d0
    end do
    do j = 1, n
      do i = j, n
        call dlarnv(1, iseed, 1, rval)
        b(i, j) = b(i, j) + (rval(1) - 0.5d0) * 0.2d0
        b(j, i) = b(i, j)
      end do
    end do

    ! FD perturbation directions (shared across all adjoint directions)
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        adir(i, j) = (rval(1) - 0.5d0) * 0.2d0
        call dlarnv(1, iseed, 1, rval)
        bdir(i, j) = (rval(1) - 0.5d0) * 0.1d0
      end do
    end do

    a_save = a; b_save = b

    ! Run primal to discover complex pairs
    a = a_save; b = b_save
    call dggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
               vl, ldvl, vr, ldvr, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGGEV primal info =', info
      stop 1
    end if

    ! Generate adjoint seeds for each direction, enforcing conjugacy for complex pairs
    do idir = 1, ndir
      i = 1
      do while (i <= n)
        call dlarnv(1, iseed, 1, rval)
        alphard(idir, i) = (rval(1) - 0.5d0) * 0.5d0
        call dlarnv(1, iseed, 1, rval)
        alphaid(idir, i) = (rval(1) - 0.5d0) * 0.5d0
        betad(idir, i) = 0.0d0
        if (i < n .and. abs(alphai(i)) > 1.0d-8) then
          alphard(idir, i+1) = alphard(idir, i)
          alphaid(idir, i+1) = -alphaid(idir, i)
          betad(idir, i+1) = 0.0d0
          i = i + 2
        else
          alphaid(idir, i) = 0.0d0
          i = i + 1
        end if
      end do
    end do

    ! Zero eigenvector seeds
    vld = 0.0d0; vrd = 0.0d0

    ! Analytical reverse mode (vector)
    a = a_save; b = b_save
    call dggev_bv('N', 'N', n, a, ad, lda, b, bd, ldb, &
                  alphar, alphard, alphai, alphaid, beta, betad, &
                  vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info, ndir)
    if (info /= 0) then
      print *, 'FAIL: DGGEV_BV info =', info, ' icase =', icase
      stop 1
    end if

    ! Compute primal eigenvalues
    a = a_save; b = b_save
    call dggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
               vl, ldvl, vr, ldvr, work, lwork, info)
    do i = 1, n
      if (abs(beta(i)) > 1.0d-15) then
        lam_r(i) = alphar(i) / beta(i)
        lam_i(i) = alphai(i) / beta(i)
      else
        lam_r(i) = 0.0d0; lam_i(i) = 0.0d0
      end if
    end do

    ! FD eigenvalues: forward
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) + h * adir(i, j)
        b(i, j) = b_save(i, j) + h * bdir(i, j)
      end do
    end do
    call dggev('V', 'V', n, a, lda, b, ldb, alphar_p, alphai_p, beta_p, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, info)
    do i = 1, n
      if (abs(beta_p(i)) > 1.0d-15) then
        lam_r_p(i) = alphar_p(i) / beta_p(i)
        lam_i_p(i) = alphai_p(i) / beta_p(i)
      else
        lam_r_p(i) = 0.0d0; lam_i_p(i) = 0.0d0
      end if
    end do

    ! FD eigenvalues: backward
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) - h * adir(i, j)
        b(i, j) = b_save(i, j) - h * bdir(i, j)
      end do
    end do
    call dggev('V', 'V', n, a, lda, b, ldb, alphar_m, alphai_m, beta_m, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, info)
    do i = 1, n
      if (abs(beta_m(i)) > 1.0d-15) then
        lam_r_m(i) = alphar_m(i) / beta_m(i)
        lam_i_m(i) = alphai_m(i) / beta_m(i)
      else
        lam_r_m(i) = 0.0d0; lam_i_m(i) = 0.0d0
      end if
    end do

    call match_eigenvalues(n, lam_r, lam_i, lam_r_p, lam_i_p)
    call match_eigenvalues(n, lam_r, lam_i, lam_r_m, lam_i_m)

    max_err = 0.0d0

    do idir = 1, ndir
      ! LHS: <Ad(idir,:,:), adir> + <Bd(idir,:,:), bdir>
      vjp_ad = 0.0d0
      do j = 1, n
        do i = 1, n
          vjp_ad = vjp_ad + ad(idir, i, j) * adir(i, j) + bd(idir, i, j) * bdir(i, j)
        end do
      end do

      ! RHS: sum_i(wd_r * dlam_r + wd_i * dlam_i) via central FD
      lp = 0.0d0; lm = 0.0d0
      do i = 1, n
        lp = lp + alphard(idir, i) * lam_r_p(i) + alphaid(idir, i) * lam_i_p(i)
        lm = lm + alphard(idir, i) * lam_r_m(i) + alphaid(idir, i) * lam_i_m(i)
      end do
      vjp_fd = (lp - lm) / (2.0d0 * h)

      abs_err = abs(vjp_fd - vjp_ad)
      abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
      rel_err = abs_err / abs_ref

      print *, '  dir', idir, ': VJP analytical =', vjp_ad, '  VJP FD =', vjp_fd, '  rel_err =', rel_err
      max_err = max(max_err, rel_err)
    end do

    print *, 'Max rel error (all dirs):', max_err
    if (max_err > tol) then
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
    double precision, intent(in) :: ref_r(nn), ref_i(nn)
    double precision, intent(inout) :: fd_r(nn), fd_i(nn)
    integer :: ii, jj, best_j
    double precision :: dist, best_dist
    double precision :: tmp_r(nn), tmp_i(nn)
    logical :: used(nn)

    used = .false.
    tmp_r = fd_r; tmp_i = fd_i

    do ii = 1, nn
      best_dist = 1.0d30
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

end program test_dggev_bv
