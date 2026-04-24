!  CGESDD_D: Forward-mode tangent for complex thin SVD via CGESDD (divide-and-conquer).
!
!  =====================================================================
SUBROUTINE CGESDD_D(jobz, m, n, a, ad, lda, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, rwork, iwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  COMPLEX, INTENT(IN) :: a(lda, *), ad(lda, *)
  REAL, INTENT(OUT) :: s(*), sd(*)
  COMPLEX, INTENT(OUT) :: u(ldu, *), du(ldu, *), vt(ldvt, *), dvt(ldvt, *)
  COMPLEX, INTENT(INOUT) :: work(*)
  REAL, INTENT(INOUT) :: rwork(*)

  INTEGER :: i, j, k, lwopt, info_sv, iw, lr_clear
  REAL :: den, eps_sep, smax2, sinvj
  COMPLEX, ALLOCATABLE :: acopy(:, :), v(:, :), tmp_kn(:, :), f(:, :), omegau(:, :), omegav(:, :)
  COMPLEX, ALLOCATABLE :: tmp_nk(:, :), tmp_mk2(:, :), imuu(:, :), uhs(:, :), uhdas(:, :), tmpkk(:, :)
  LOGICAL :: lsame
  EXTERNAL :: CGESDD, CGEMM, CLACPY, CLASET, LSAME

  COMPLEX, PARAMETER :: czero = (0.0e0, 0.0e0), cone = (1.0e0, 0.0e0)
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  info = 0
  IF (m < 0 .OR. n < 0) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'S')) THEN
    info = -2
    RETURN
  END IF

  k = min(m, n)
  lr_clear = max(5 * k - 4, 3 * k + max(m, n), 1)
  ALLOCATE(acopy(lda, n))
  CALL CLACPY('A', m, n, a, lda, acopy, lda)
  IF (lwork > 0) THEN
    DO iw = 1, lwork
      work(iw) = czero
    END DO
  END IF
  DO iw = 1, lr_clear
    rwork(iw) = 0.0_wp
  END DO

  CALL CGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info_sv)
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
    info = -16
    work(1) = CMPLX(REAL(lwopt), 0.0e0)
    DEALLOCATE(acopy)
    RETURN
  END IF

  CALL CLACPY('A', m, n, a, lda, acopy, lda)
  IF (lwork > 0) THEN
    DO iw = 1, lwork
      work(iw) = czero
    END DO
  END IF
  DO iw = 1, lr_clear
    rwork(iw) = 0.0_wp
  END DO
  CALL CGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info_sv)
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

  CALL CGEMM('C', 'N', k, n, m, cone, u, ldu, ad, lda, czero, tmp_kn, k)
  CALL CGEMM('N', 'N', k, k, n, cone, tmp_kn, k, v, n, czero, f, k)

  DO i = 1, k
    sd(i) = REAL(f(i, i))
  END DO

  IF (k == 0) THEN
    DEALLOCATE(v, tmp_kn, f, omegau, omegav)
    RETURN
  END IF

  smax2 = s(1) * s(1)
  IF (k > 1 .AND. s(k) > 0.0_wp) THEN
    smax2 = max(smax2, s(k) * s(k))
  END IF
  ! Single precision: be more aggressive about declaring near-collisions.
  eps_sep = max(1.0e-6 * smax2, 1.0e-30)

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
      omegau(i, j) = (s(i) * f(i, j) + s(j) * CONJG(f(j, i))) / den
      omegav(i, j) = (s(j) * f(i, j) + s(i) * CONJG(f(j, i))) / den
    END DO
  END DO

  DO i = 1, k
    IF (s(i) > 1.0e-15 * sqrt(smax2)) THEN
      omegau(i, i) = (f(i, i) - CMPLX(REAL(f(i, i)), 0.0e0)) / (2.0e0 * s(i))
      omegav(i, i) = omegau(i, i)
    END IF
  END DO

  CALL CGEMM('N', 'N', m, k, k, cone, u, ldu, omegau, k, czero, du, ldu)
  CALL CGEMM('N', 'N', k, n, k, -cone, omegav, k, vt, ldvt, czero, dvt, ldvt)

  IF (m > n) THEN
    ALLOCATE(tmp_nk(n, k), tmp_mk2(m, k), imuu(m, m))
    DO j = 1, k
      sinvj = 1.0_wp / s(j)
      IF (s(j) <= 1.0e-15 * sqrt(smax2)) sinvj = 0.0_wp
      DO i = 1, n
        tmp_nk(i, j) = v(i, j) * sinvj
      END DO
    END DO
    CALL CGEMM('N', 'N', m, k, n, cone, ad, lda, tmp_nk, n, czero, tmp_mk2, m)
    CALL CLASET('A', m, m, czero, cone, imuu, m)
    CALL CGEMM('N', 'C', m, m, k, -cone, u, ldu, u, ldu, cone, imuu, m)
    CALL CGEMM('N', 'N', m, k, m, cone, imuu, m, tmp_mk2, m, cone, du, ldu)
    DEALLOCATE(tmp_nk, tmp_mk2, imuu)
  ELSE IF (m < n) THEN
    ALLOCATE(uhs(k, m), uhdas(k, n), tmpkk(k, k), tmp_mk2(k, n))
    DO j = 1, m
      DO i = 1, k
        sinvj = 1.0_wp / s(i)
        IF (s(i) <= 1.0e-15 * sqrt(smax2)) sinvj = 0.0_wp
        uhs(i, j) = CONJG(u(j, i)) * sinvj
      END DO
    END DO
    CALL CGEMM('N', 'N', k, n, m, cone, uhs, k, ad, lda, czero, uhdas, k)
    CALL CGEMM('N', 'N', k, k, n, cone, uhdas, k, v, n, czero, tmpkk, k)
    CALL CGEMM('N', 'N', k, n, k, cone, tmpkk, k, vt, ldvt, czero, tmp_mk2, k)
    DO j = 1, n
      DO i = 1, k
        dvt(i, j) = dvt(i, j) + uhdas(i, j) - tmp_mk2(i, j)
      END DO
    END DO
    DEALLOCATE(uhs, uhdas, tmpkk, tmp_mk2)
  END IF

  DEALLOCATE(v, tmp_kn, f, omegau, omegav)

END SUBROUTINE CGESDD_D
