!  ZGESVD_DV: Vector forward for ZGESVD (JOBU=JOBVT='S').
!
!  NAD: declared second dimension of AD in the caller (>= N); see ZGESVD_DV.
!
!  =====================================================================
SUBROUTINE ZGESVD_DV(jobu, jobvt, m, n, lda, nad, lds, a, ad, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, rwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobu, jobvt
  INTEGER, INTENT(IN) :: m, n, lda, nad, lds, ldu, ldvt, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(ndir, lda, nad)
  DOUBLE PRECISION, INTENT(OUT) :: s(lds), sd(ndir, lds)
  COMPLEX*16, INTENT(OUT) :: u(ldu, lds), du(ndir, ldu, lds), vt(ldvt, n), dvt(ndir, ldvt, n)
  COMPLEX*16, INTENT(INOUT) :: work(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*)

  INTEGER :: i, j, idir, k, lwopt, info_sv, iw, lr_clear
  DOUBLE PRECISION :: den, eps_sep, smax2, sinvj
  COMPLEX*16, ALLOCATABLE :: acopy(:, :), v(:, :), tmp_kn(:, :), f(:, :), omegau(:, :), omegav(:, :)
  COMPLEX*16, ALLOCATABLE :: tmp_nk(:, :), tmp_mk2(:, :), imuu(:, :), uhs(:, :), uhdas(:, :), tmpkk(:, :)
  COMPLEX*16, ALLOCATABLE :: ad_dir(:, :), du_tmp(:, :), dvt_tmp(:, :)
  LOGICAL :: lsame
  EXTERNAL :: ZGESVD, ZGEMM, ZLACPY, ZLASET, LSAME

  COMPLEX*16, PARAMETER :: czero = (0.0d0, 0.0d0), cone = (1.0d0, 0.0d0)
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

  info = 0
  IF (m < 0 .OR. n < 0 .OR. ndir < 1) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. (LSAME(jobu, 'S') .AND. LSAME(jobvt, 'S'))) THEN
    info = -2
    RETURN
  END IF

  k = min(m, n)
  IF (lds < k) THEN
    info = -6
    RETURN
  END IF
  IF (nad < n) THEN
    info = -7
    RETURN
  END IF
  lr_clear = max(5 * k - 4, 3 * k + max(m, n), 1)
  ALLOCATE(acopy(lda, n))
  CALL ZLACPY('A', m, n, a, lda, acopy, lda)
  DO iw = 1, lwork
    work(iw) = czero
  END DO
  DO iw = 1, lr_clear
    rwork(iw) = 0.0_wp
  END DO

  CALL ZGESVD(jobu, jobvt, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, rwork, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(acopy)
    RETURN
  END IF
  lwopt = INT(REAL(work(1)))
  IF (lwork == -1) THEN
    info = 0
    DEALLOCATE(acopy)
    RETURN
  END IF
  IF (lwork < lwopt) THEN
    info = -13
    work(1) = CMPLX(REAL(lwopt), 0.0d0)
    DEALLOCATE(acopy)
    RETURN
  END IF

  CALL ZLACPY('A', m, n, a, lda, acopy, lda)
  DO iw = 1, lwork
    work(iw) = czero
  END DO
  DO iw = 1, lr_clear
    rwork(iw) = 0.0_wp
  END DO
  CALL ZGESVD(jobu, jobvt, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, info_sv)
  DEALLOCATE(acopy)
  IF (info_sv /= 0) THEN
    info = info_sv
    RETURN
  END IF

  ALLOCATE(v(n, k), tmp_kn(k, n), f(k, k), omegau(k, k), omegav(k, k))
  DO j = 1, k
    DO i = 1, n
      v(i, j) = CONJG(vt(j, i))
    END DO
  END DO

  IF (k == 0) THEN
    DEALLOCATE(v, tmp_kn, f, omegau, omegav)
    RETURN
  END IF

  smax2 = s(1) * s(1)
  IF (k > 1 .AND. s(k) > 0.0_wp) THEN
    smax2 = max(smax2, s(k) * s(k))
  END IF
  eps_sep = max(1.0d-14 * smax2, 1.0d-30)

  DO idir = 1, ndir
    ALLOCATE(ad_dir(lda, n), du_tmp(ldu, k), dvt_tmp(ldvt, n))
    DO j = 1, n
      DO i = 1, m
        ad_dir(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL ZGEMM('C', 'N', k, n, m, cone, u, ldu, ad_dir, lda, czero, tmp_kn, k)
    CALL ZGEMM('N', 'N', k, k, n, cone, tmp_kn, k, v, n, czero, f, k)

    DO i = 1, k
      sd(idir, i) = REAL(f(i, i))
    END DO

    omegau = czero
    omegav = czero
    DO j = 1, k
      DO i = 1, k
        IF (i == j) CYCLE
        den = s(i) * s(i) - s(j) * s(j)
        IF (ABS(den) <= eps_sep) THEN
          info = 2
          DEALLOCATE(v, tmp_kn, f, omegau, omegav)
          RETURN
        END IF
        omegau(i, j) = -(s(j) * f(i, j) + s(i) * CONJG(f(j, i))) / den
        omegav(i, j) = -(s(i) * f(i, j) + s(j) * CONJG(f(j, i))) / den
      END DO
    END DO

    DO i = 1, k
      IF (s(i) > 1.0d-15 * sqrt(smax2)) THEN
        omegau(i, i) = (f(i, i) - CMPLX(REAL(f(i, i)), 0.0d0)) / (2.0d0 * s(i))
        omegav(i, i) = omegau(i, i)
      END IF
    END DO

    CALL ZGEMM('N', 'N', m, k, k, cone, u, ldu, omegau, k, czero, du_tmp, ldu)
    CALL ZGEMM('N', 'N', k, n, k, -cone, omegav, k, vt, ldvt, czero, dvt_tmp, ldvt)

    IF (m > n) THEN
      ALLOCATE(tmp_nk(n, k), tmp_mk2(m, k), imuu(m, m))
      DO j = 1, k
        sinvj = 1.0_wp / s(j)
        IF (s(j) <= 1.0d-15 * sqrt(smax2)) sinvj = 0.0_wp
        DO i = 1, n
          tmp_nk(i, j) = v(i, j) * sinvj
        END DO
      END DO
      CALL ZGEMM('N', 'N', m, k, n, cone, ad_dir, lda, tmp_nk, n, czero, tmp_mk2, m)
      CALL ZLASET('A', m, m, czero, cone, imuu, m)
      CALL ZGEMM('N', 'C', m, m, k, -cone, u, ldu, u, ldu, cone, imuu, m)
      CALL ZGEMM('N', 'N', m, k, m, cone, imuu, m, tmp_mk2, m, cone, du_tmp, ldu)
      DEALLOCATE(tmp_nk, tmp_mk2, imuu)
    ELSE IF (m < n) THEN
      ALLOCATE(uhs(k, m), uhdas(k, n), tmpkk(k, k), tmp_mk2(k, n))
      DO j = 1, m
        DO i = 1, k
          sinvj = 1.0_wp / s(i)
          IF (s(i) <= 1.0d-15 * sqrt(smax2)) sinvj = 0.0_wp
          uhs(i, j) = CONJG(u(j, i)) * sinvj
        END DO
      END DO
      CALL ZGEMM('N', 'N', k, n, m, cone, uhs, k, ad_dir, lda, czero, uhdas, k)
      CALL ZGEMM('N', 'N', k, k, n, cone, uhdas, k, v, n, czero, tmpkk, k)
      CALL ZGEMM('N', 'N', k, n, k, cone, tmpkk, k, vt, ldvt, czero, tmp_mk2, k)
      DO j = 1, n
        DO i = 1, k
          dvt_tmp(i, j) = dvt_tmp(i, j) + uhdas(i, j) - tmp_mk2(i, j)
        END DO
      END DO
      DEALLOCATE(uhs, uhdas, tmpkk, tmp_mk2)
    END IF
    DO j = 1, k
      DO i = 1, m
        du(idir, i, j) = du_tmp(i, j)
      END DO
    END DO
    DO j = 1, n
      DO i = 1, k
        dvt(idir, i, j) = dvt_tmp(i, j)
      END DO
    END DO
    DEALLOCATE(ad_dir, du_tmp, dvt_tmp)
  END DO

  DEALLOCATE(v, tmp_kn, f, omegau, omegav)

END SUBROUTINE ZGESVD_DV
