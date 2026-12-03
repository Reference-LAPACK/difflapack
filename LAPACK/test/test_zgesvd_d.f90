! Scalar forward: ZGESVD_D vs central FD on singular values and phase-invariant FD
! on U / VT tangents (thin JOBU=JOBVT='S'); tall and wide.
!
!  Random dense matrices often yield nearly degenerate singular values in single
!  precision; we use diagonal-dominant A (exponentially spaced diagonal + tiny
!  off-diagonal noise).  work/rwork are cleared before each standalone ZGESVD.
!  Singular-vector FD uses per-column / per-row complex*16 phase alignment to the
!  primal factors, then projects the residual orthogonal to the corresponding
!  primal singular vector (gauge direction).
!
!  dσ is checked against a central FD computed in double precision (ZGESVD on
!  promoted A ± h·Ad) so the scalar gate is not dominated by single-precision SVD noise.
program test_zgesvd_d
  implicit none

  integer, parameter :: lda = 9, nmax = 8, ldu = 9, ldvt = 8, kmax = 5, lrwork = 5 * nmax
  double precision, parameter :: h = 5.0d-4
  double precision, parameter :: fail_tol = 9.0d-2
  double precision, parameter :: fail_tol_gauge = 1.0d-1

  character, parameter :: jobu = 'S', jobvt = 'S'

  external :: zgesvd, zgesvd_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, info_fd, lwork, lwork_z, i, j, ii, icase, m, n, k, iseed(4), iw, lr_clear, jj
  double precision :: rwork(lrwork)
  complex*16 :: a(lda, nmax), ad(lda, nmax), a_fd(lda, nmax)
  double precision :: s(kmax), sd(kmax), s_p(kmax), s_m(kmax)
  complex*16 :: u(ldu, kmax), du(ldu, kmax), vt(ldvt, nmax), dvt(ldvt, nmax)
  complex*16 :: u_fd(ldu, kmax), vt_fd(ldvt, nmax), u_p(ldu, kmax), u_m(ldu, kmax)
  complex*16 :: vt_p(ldvt, nmax), vt_m(ldvt, nmax)
  complex*16 :: vec_du(ldu), vec_dvt(ldvt), cp, cm, alp_p, alp_m, cpr
  complex*16, allocatable :: work(:)
  complex*16, allocatable :: wkz(:)
  complex*16 :: az(lda, nmax), adz(lda, nmax), afdz(lda, nmax)
  complex*16 :: uzu(1, 1), vtz(1, 1)
  double precision :: spz(kmax), smz(kmax), rwkz(lrwork), h8
  double precision :: rval(1), rval2(1), abs_err, abs_ref, rel_err, max_rel, max_gdu, max_gdvt, sig_thresh, fd_est, fd_sp

  allocate (work(1))

  do icase = 1, 2
    if (icase == 1) then
      m = 9
      n = 5
    else
      m = 5
      n = 8
    end if
    k = min(m, n)
    lr_clear = min(max(5 * k - 4, 3 * k + max(m, n), 1), lrwork)

    iseed = (/4082, MOD(192+(420 + icase)*7, 4096), MOD(2596+(420 + icase)*13, 4096), 2*MOD(825+(420 + icase)*19, 2048)+1/)

    a = (0.0d0, 0.0d0)
    do j = 1, k
      a(j, j) = cmplx(3.0d0**real(j),  0.04d0 * real(j), 8)
    end do
    do j = 1, n
      do i = 1, m
        if (i /= j) then
          call dlarnv(1, iseed, 1, rval)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = cmplx((rval(1) - 0.5d0) * 3.0d-2,  (rval2(1) - 0.5d0) * 3.0d-2, 8)
        end if
      end do
    end do

    ad = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        call dlarnv(1, iseed, 1, rval2)
        ad(i, j) = cmplx((rval(1) - 0.5d0) * 0.15d0,  (rval2(1) - 0.5d0) * 0.15d0, 8)
      end do
    end do

    call zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, rwork, info)
    lwork = int(real(work(1)))
    deallocate (work)
    allocate (work(lwork))

    call zgesvd_d(jobu, jobvt, m, n, a, ad, lda, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, rwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values (ZGESVD_D)', icase
      deallocate (work)
      allocate (work(1))
      cycle
    end if
    if (info /= 0) then
      print *, 'FAIL: ZGESVD_D info = ', info, ' icase = ', icase
      stop 1
    end if

    do j = 1, n
      do i = 1, m
        az(i, j) = dcmplx(dble(real(a(i, j))), dble(dimag(a(i, j))))
        adz(i, j) = dcmplx(dble(real(ad(i, j))), dble(dimag(ad(i, j))))
      end do
    end do
    h8 = 5.0d-7
    allocate (wkz(1))
    call zgesvd('N', 'N', m, n, az, lda, spz, uzu, 1, vtz, 1, wkz, -1, rwkz, info_fd)
    if (info_fd /= 0) stop 1
    lwork_z = int(dble(wkz(1)))
    deallocate (wkz)
    allocate (wkz(lwork_z))

    afdz = az
    do j = 1, n
      do ii = 1, m
        afdz(ii, j) = az(ii, j) + h8 * adz(ii, j)
      end do
    end do
    wkz = (0.0d0, 0.0d0)
    rwkz = 0.0d0
    call zgesvd('N', 'N', m, n, afdz, lda, spz, uzu, 1, vtz, 1, wkz, lwork_z, rwkz, info_fd)
    if (info_fd /= 0) stop 1
    afdz = az
    do j = 1, n
      do ii = 1, m
        afdz(ii, j) = az(ii, j) - h8 * adz(ii, j)
      end do
    end do
    wkz = (0.0d0, 0.0d0)
    rwkz = 0.0d0
    call zgesvd('N', 'N', m, n, afdz, lda, smz, uzu, 1, vtz, 1, wkz, lwork_z, rwkz, info_fd)
    if (info_fd /= 0) stop 1
    deallocate (wkz)

    max_rel = 0.0d0
    do i = 1, k
      fd_sp = real((spz(i) - smz(i)) / (2.0d0 * h8))
      fd_est = abs(fd_sp)
      abs_err = abs(fd_sp - sd(i))
      abs_ref = max(abs(sd(i)), fd_est, 1.0d-5 * s(1), 1.0d-6)
      rel_err = abs_err / abs_ref
      max_rel = max(max_rel, rel_err)
    end do

    print *, 'icase, Max rel error (dS vs FD): ', icase, max_rel
    if (max_rel > fail_tol) then
      print *, 'FAIL: singular value tangent icase = ', icase
      stop 1
    end if

    sig_thresh = 1.0d-3 * s(1)
    a_fd = a
    do j = 1, n
      do ii = 1, m
        a_fd(ii, j) = a(ii, j) + h * ad(ii, j)
      end do
    end do
    do iw = 1, lwork
      work(iw) = (0.0d0, 0.0d0)
    end do
    do iw = 1, lr_clear
      rwork(iw) = 0.0d0
    end do
    call zgesvd(jobu, jobvt, m, n, a_fd, lda, s_p, u_p, ldu, vt_p, ldvt, work, lwork, rwork, info_fd)
    if (info_fd /= 0) stop 1
    a_fd = a
    do j = 1, n
      do ii = 1, m
        a_fd(ii, j) = a(ii, j) - h * ad(ii, j)
      end do
    end do
    do iw = 1, lwork
      work(iw) = (0.0d0, 0.0d0)
    end do
    do iw = 1, lr_clear
      rwork(iw) = 0.0d0
    end do
    call zgesvd(jobu, jobvt, m, n, a_fd, lda, s_m, u_m, ldu, vt_m, ldvt, work, lwork, rwork, info_fd)
    if (info_fd /= 0) stop 1

    max_gdu = 0.0d0
    max_gdvt = 0.0d0
    do jj = 1, k
      if (s(jj) < sig_thresh) cycle
      cp = (0.0d0, 0.0d0)
      cm = (0.0d0, 0.0d0)
      do ii = 1, m
        cp = cp + conjg(u(ii, jj)) * u_p(ii, jj)
        cm = cm + conjg(u(ii, jj)) * u_m(ii, jj)
      end do
      if (abs(cp) < 1.0d-8 .or. abs(cm) < 1.0d-8) cycle
      alp_p = conjg(cp) / abs(cp)
      alp_m = conjg(cm) / abs(cm)
      cpr = (0.0d0, 0.0d0)
      do ii = 1, m
        vec_du(ii) = (u_p(ii, jj) * alp_p - u_m(ii, jj) * alp_m) / (2.0d0 * h) - du(ii, jj)
        cpr = cpr + conjg(u(ii, jj)) * vec_du(ii)
      end do
      do ii = 1, m
        max_gdu = max(max_gdu, abs(vec_du(ii) - u(ii, jj) * cpr))
      end do

      cp = (0.0d0, 0.0d0)
      cm = (0.0d0, 0.0d0)
      do ii = 1, n
        cp = cp + conjg(vt(jj, ii)) * vt_p(jj, ii)
        cm = cm + conjg(vt(jj, ii)) * vt_m(jj, ii)
      end do
      if (abs(cp) < 1.0d-8 .or. abs(cm) < 1.0d-8) cycle
      alp_p = conjg(cp) / abs(cp)
      alp_m = conjg(cm) / abs(cm)
      cpr = (0.0d0, 0.0d0)
      do ii = 1, n
        vec_dvt(ii) = (vt_p(jj, ii) * alp_p - vt_m(jj, ii) * alp_m) / (2.0d0 * h) - dvt(jj, ii)
        cpr = cpr + conjg(vt(jj, ii)) * vec_dvt(ii)
      end do
      do ii = 1, n
        max_gdvt = max(max_gdvt, abs(vec_dvt(ii) - vt(jj, ii) * cpr))
      end do
    end do

    print *, 'icase, Max gauge-invariant err (dU,dVT vs FD): ', icase, max_gdu, max_gdvt
    if (max_gdu > fail_tol_gauge .or. max_gdvt > fail_tol_gauge) then
      print *, 'FAIL: singular-vector tangent FD icase = ', icase
      stop 1
    end if

    deallocate (work)
    allocate (work(1))
  end do

  deallocate (work)
  print *, 'PASS.'
end program test_zgesvd_d
