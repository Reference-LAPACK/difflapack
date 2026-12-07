! Test program for SGGEV_D: forward-mode derivatives of generalized eigenvalues (SP).

program test_sggev_d
  implicit none

  integer, parameter :: n = 6, lda = n, ldb = n, ldvl = n, ldvr = n
  real, parameter :: h = 1.0e-3
  real, parameter :: tol_ev = 1.0e-1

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
  real :: alphar(n), alphard(n), alphai(n), alphaid(n)
  real :: beta(n), betad(n)
  real :: vl(ldvl, n), vld(ldvl, n), vr(ldvr, n), vrd(ldvr, n)
  real, allocatable :: work(:)

  real :: alphar_p(n), alphai_p(n), beta_p(n)
  real :: alphar_m(n), alphai_m(n), beta_m(n)
  real :: vl_fd(ldvl, n), vr_fd(ldvr, n)
  real :: lam_r(n), lam_i(n), lam_r_p(n), lam_i_p(n), lam_r_m(n), lam_i_m(n)

  real :: rval(1), fd_r, fd_i, rel_err, ref_val, max_err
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

    a = 0.0; b = 0.0; ad = 0.0; bd = 0.0

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5) * 0.3
      end do
    end do
    do i = 1, n
      a(i, i) = a(i, i) + real(i) * 2.0
    end do

    if (icase == 2) then
      a(1, 2) = a(1, 2) + 3.0
      a(2, 1) = a(2, 1) - 3.0
      a(3, 4) = a(3, 4) + 2.0
      a(4, 3) = a(4, 3) - 2.0
    end if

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

    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        ad(i, j) = (rval(1) - 0.5) * 0.2
        call slarnv(1, iseed, 1, rval)
        bd(i, j) = (rval(1) - 0.5) * 0.1
      end do
    end do

    a_save = a; b_save = b

    call sggev('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
               vl, ldvl, vr, ldvr, work, -1, info)
    lwork = max(int(work(1)), 8*n)
    deallocate(work); allocate(work(lwork))

    a = a_save; b = b_save
    call sggev_d('V', 'V', n, a, ad, lda, b, bd, ldb, &
                 alphar, alphard, alphai, alphaid, beta, betad, &
                 vl, vld, ldvl, vr, vrd, ldvr, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: SGGEV_D info =', info, ' icase =', icase
      stop 1
    end if

    do i = 1, n
      if (abs(beta(i)) > 1.0e-10) then
        lam_r(i) = alphar(i) / beta(i)
        lam_i(i) = alphai(i) / beta(i)
      else
        lam_r(i) = 0.0; lam_i(i) = 0.0
      end if
    end do

    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) + h * ad(i, j)
        b(i, j) = b_save(i, j) + h * bd(i, j)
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

    do j = 1, n
      do i = 1, n
        a(i, j) = a_save(i, j) - h * ad(i, j)
        b(i, j) = b_save(i, j) - h * bd(i, j)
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

    call match_eigenvalues(n, lam_r, lam_i, lam_r_p, lam_i_p)
    call match_eigenvalues(n, lam_r, lam_i, lam_r_m, lam_i_m)

    max_err = 0.0
    do i = 1, n
      fd_r = (lam_r_p(i) - lam_r_m(i)) / (2.0 * h)
      fd_i = (lam_i_p(i) - lam_i_m(i)) / (2.0 * h)

      ref_val = max(abs(alphard(i)), abs(fd_r), 1.0e-6)
      rel_err = abs(alphard(i) - fd_r) / ref_val
      max_err = max(max_err, rel_err)

      if (abs(alphaid(i)) > 1.0e-10 .or. abs(fd_i) > 1.0e-10) then
        ref_val = max(abs(alphaid(i)), abs(fd_i), 1.0e-6)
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

end program test_sggev_d
