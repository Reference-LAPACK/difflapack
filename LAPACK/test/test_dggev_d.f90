! Test program for DGGEV_D: forward-mode derivatives of generalized eigenvalues.
! Case 1: well-separated real eigenvalues
! Case 2: matrix pair with complex conjugate eigenvalue pairs

program test_dggev_d
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  double precision, parameter :: h = 1.0d-7
  double precision, parameter :: tol_ev = 1.0d-4

  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, icase, iseed(4)
  double precision :: a(lda, n), b(ldb, n), ad(lda, n), bd(ldb, n)
  double precision :: a_save(lda, n), b_save(ldb, n)
  double precision :: alphar(n), alphard(n), alphai(n), alphaid(n)
  double precision :: beta(n), betad(n)
  double precision :: vl(ldvl, n), vld(ldvl, n), vr(ldvr, n), vrd(ldvr, n)
  double precision, allocatable :: work(:)

  double precision :: alphar_p(n), alphai_p(n), beta_p(n)
  double precision :: alphar_m(n), alphai_m(n), beta_m(n)
  double precision :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  double precision :: lam_r(n), lam_i(n), lam_r_p(n), lam_i_p(n), lam_r_m(n), lam_i_m(n)

  double precision :: rval(1), fd_r, fd_i, rel_err, ref_val, max_err
  logical :: pass

  pass = .true.
  allocate(work(1))

  do icase = 1, 2
    if (icase == 1) then
      print *, 'Case 1: real eigenvalues'
    else
      print *, 'Case 2: complex eigenvalue pairs'
    end if

    iseed = (/2024, MOD(1357+(300+icase)*7, 4096), &
              MOD(2468+(300+icase)*13, 4096), &
              2*MOD(913+(300+icase)*19, 2048)+1/)

    a = 0.0d0; b = 0.0d0; ad = 0.0d0; bd = 0.0d0

    ! Generate A with well-separated eigenvalues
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
      ! Add rotation blocks for complex pairs
      a(1, 2) = a(1, 2) + 3.0d0
      a(2, 1) = a(2, 1) - 3.0d0
      a(3, 4) = a(3, 4) + 2.0d0
      a(4, 3) = a(4, 3) - 2.0d0
    end if

    ! Generate SPD B (B = I + small random symmetric)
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

    ! Generate perturbation directions
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad(i, j) = (rval(1) - 0.5d0) * 0.2d0
        call dlarnv(1, iseed, 1, rval)
        bd(i, j) = (rval(1) - 0.5d0) * 0.1d0
      end do
    end do

    a_save = a; b_save = b

    ! Workspace query
    call dggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
               vl, ldvl, vr, ldvr, work, -1, info)
    lwork = max(int(work(1)), 8*n)
    deallocate(work); allocate(work(lwork))

    ! Analytical derivatives
    a = a_save; b = b_save
    call dggev_d('V', 'V', n, a, ad, lda, b, bd, ldb, &
                 alphar, alphard, alphai, alphaid, beta, betad, &
                 vl, vld, ldvl, vr, vrd, ldvr, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGGEV_D info =', info, ' icase =', icase
      stop 1
    end if

    ! Compute eigenvalues λ = α/β
    do i = 1, n
      if (abs(beta(i)) > 1.0d-15) then
        lam_r(i) = alphar(i) / beta(i)
        lam_i(i) = alphai(i) / beta(i)
      else
        lam_r(i) = 0.0d0
        lam_i(i) = 0.0d0
      end if
    end do

    ! Forward FD: (A + h*dA, B + h*dB)
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) + h * ad(i, j)
        b(i, j) = b_save(i, j) + h * bd(i, j)
      end do
    end do
    call dggev('V', 'V', n, a, lda, b, ldb, alphar_p, alphai_p, beta_p, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGGEV (+h) info =', info
      stop 1
    end if

    do i = 1, n
      if (abs(beta_p(i)) > 1.0d-15) then
        lam_r_p(i) = alphar_p(i) / beta_p(i)
        lam_i_p(i) = alphai_p(i) / beta_p(i)
      else
        lam_r_p(i) = 0.0d0
        lam_i_p(i) = 0.0d0
      end if
    end do

    ! Backward FD: (A - h*dA, B - h*dB)
    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) - h * ad(i, j)
        b(i, j) = b_save(i, j) - h * bd(i, j)
      end do
    end do
    call dggev('V', 'V', n, a, lda, b, ldb, alphar_m, alphai_m, beta_m, &
               vl_fd, ldvl, vr_fd, ldvr, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: DGGEV (-h) info =', info
      stop 1
    end if

    do i = 1, n
      if (abs(beta_m(i)) > 1.0d-15) then
        lam_r_m(i) = alphar_m(i) / beta_m(i)
        lam_i_m(i) = alphai_m(i) / beta_m(i)
      else
        lam_r_m(i) = 0.0d0
        lam_i_m(i) = 0.0d0
      end if
    end do

    ! Match FD eigenvalues to primal by nearest-neighbor
    call match_eigenvalues(n, lam_r, lam_i, lam_r_p, lam_i_p)
    call match_eigenvalues(n, lam_r, lam_i, lam_r_m, lam_i_m)

    ! Compare central FD vs analytical
    max_err = 0.0d0
    do i = 1, n
      fd_r = (lam_r_p(i) - lam_r_m(i)) / (2.0d0 * h)
      fd_i = (lam_i_p(i) - lam_i_m(i)) / (2.0d0 * h)

      ref_val = max(abs(alphard(i)), abs(fd_r), 1.0d-12)
      rel_err = abs(alphard(i) - fd_r) / ref_val
      max_err = max(max_err, rel_err)

      if (abs(alphaid(i)) > 1.0d-15 .or. abs(fd_i) > 1.0d-15) then
        ref_val = max(abs(alphaid(i)), abs(fd_i), 1.0d-12)
        rel_err = abs(alphaid(i) - fd_i) / ref_val
        max_err = max(max_err, rel_err)
      end if
    end do

    print *, 'Max rel error (dλ vs FD):', max_err
    if (max_err > tol_ev) then
      print *, 'FAIL: eigenvalue derivative icase =', icase
      pass = .false.
    end if

    print *, ''
    deallocate(work); allocate(work(1))
  end do

  deallocate(work)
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

end program test_dggev_d
