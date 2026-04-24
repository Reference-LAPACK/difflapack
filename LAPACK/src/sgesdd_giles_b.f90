!  SGESDD_B: Reverse-mode (VJP) for real thin SVD, SGESDD JOBZ='S'.
!
!  Primal on internal copy of A; user A unchanged.  Outputs U, S, VT match SGESDD(A).
!  Cotangents: SBAR (K), UBAR (M×K), VTBAR (K×N).  Returns ADB = bar{A} (M×N).
!
!  IWORK must have dimension at least 8*min(M,N).
!
!  Body: SGESDD_GILES_REV1 (also used by SGESDD_BV; *_giles_bv does not call *_B).
!
!  =====================================================================
SUBROUTINE SGESDD_B(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, iwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(OUT) :: adb(lda, *)
  REAL, INTENT(OUT) :: s(*)
  REAL, INTENT(IN) :: sbar(*)
  REAL, INTENT(OUT) :: u(ldu, *), vt(ldvt, *)
  REAL, INTENT(IN) :: ubar(ldu, *), vtbar(ldvt, *)
  REAL, INTENT(INOUT) :: work(*)

  LOGICAL :: lsame
  EXTERNAL :: LSAME, SGESDD_GILES_REV1

  info = 0
  IF (m < 0 .OR. n < 0) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'S')) THEN
    info = -2
    RETURN
  END IF

  CALL SGESDD_GILES_REV1(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, iwork, info)

END SUBROUTINE SGESDD_B

!  =====================================================================
SUBROUTINE SGESDD_GILES_REV1(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, iwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(OUT) :: adb(lda, *)
  REAL, INTENT(OUT) :: s(*)
  REAL, INTENT(IN) :: sbar(*)
  REAL, INTENT(OUT) :: u(ldu, *), vt(ldvt, *)
  REAL, INTENT(IN) :: ubar(ldu, *), vtbar(ldvt, *)
  REAL, INTENT(INOUT) :: work(*)

  INTEGER :: i, j, k, lwopt, info_sv
  REAL :: den, eps_sep, smax2, sinvj
  REAL, ALLOCATABLE :: acopy(:, :), v(:, :), vbar(:, :)
  REAL, ALLOCATABLE :: tmpkk(:, :), tmpkk2(:, :), skewu(:, :), skewv(:, :), bmid(:, :)
  REAL, ALLOCATABLE :: imuu(:, :), imvv(:, :), tmpmk(:, :), tmpkn(:, :)
  EXTERNAL :: SGESDD, SGEMM, SLACPY, SLASET

  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  info = 0

  k = min(m, n)
  CALL SLASET('A', m, n, 0.0_wp, 0.0_wp, adb, lda)

  ALLOCATE(acopy(lda, n))
  CALL SLACPY('A', m, n, a, lda, acopy, lda)

  CALL SGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(acopy)
    RETURN
  END IF
  lwopt = INT(work(1))
  IF (lwork < lwopt) THEN
    info = -3
    work(1) = REAL(lwopt, wp)
    DEALLOCATE(acopy)
    RETURN
  END IF

  CALL SLACPY('A', m, n, a, lda, acopy, lda)
  CALL SGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info_sv)
  DEALLOCATE(acopy)
  IF (info_sv /= 0) THEN
    info = info_sv
    RETURN
  END IF

  IF (k == 0) THEN
    RETURN
  END IF

  smax2 = s(1) * s(1)
  IF (k > 1 .AND. s(k) > 0.0_wp) THEN
    smax2 = max(smax2, s(k) * s(k))
  END IF
  eps_sep = max(1.0e-14 * smax2, 1.0e-30)

  ALLOCATE(v(n, k), vbar(n, k), tmpkk(k, k), tmpkk2(k, k), skewu(k, k), skewv(k, k), bmid(k, k))
  ALLOCATE(imuu(m, m), imvv(n, n), tmpmk(m, k), tmpkn(k, n))

  DO j = 1, k
    DO i = 1, n
      v(i, j) = vt(j, i)
      vbar(i, j) = vtbar(j, i)
    END DO
  END DO

  CALL SGEMM('T', 'N', k, k, m, 1.0_wp, u, ldu, ubar, ldu, 0.0_wp, tmpkk, k)
  DO j = 1, k
    DO i = 1, k
      skewu(i, j) = tmpkk(i, j) - tmpkk(j, i)
    END DO
  END DO

  CALL SGEMM('T', 'N', k, k, n, 1.0_wp, v, n, vbar, n, 0.0_wp, tmpkk, k)
  CALL SGEMM('N', 'N', k, k, n, 1.0_wp, vtbar, ldvt, v, n, 0.0_wp, tmpkk2, k)
  DO j = 1, k
    DO i = 1, k
      skewv(i, j) = tmpkk(i, j) - tmpkk2(i, j)
    END DO
  END DO

  DO j = 1, k
    DO i = 1, k
      IF (i == j) THEN
        bmid(i, j) = 0.0_wp
      ELSE
        den = s(j) * s(j) - s(i) * s(i)
        IF (ABS(den) <= eps_sep) THEN
          info = 2
          DEALLOCATE(v, vbar, tmpkk, tmpkk2, skewu, skewv, bmid, imuu, imvv, tmpmk, tmpkn)
          RETURN
        END IF
        bmid(i, j) = skewu(i, j) * s(j) / den + s(i) * skewv(i, j) / den
      END IF
    END DO
  END DO

  CALL SGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, bmid, k, 0.0_wp, tmpmk, m)
  CALL SGEMM('N', 'N', m, n, k, 1.0_wp, tmpmk, m, vt, ldvt, 1.0_wp, adb, lda)

  DO j = 1, k
    DO i = 1, k
      IF (i == j) THEN
        bmid(i, j) = sbar(i)
      ELSE
        bmid(i, j) = 0.0_wp
      END IF
    END DO
  END DO
  CALL SGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, bmid, k, 0.0_wp, tmpmk, m)
  CALL SGEMM('N', 'N', m, n, k, 1.0_wp, tmpmk, m, vt, ldvt, 1.0_wp, adb, lda)

  CALL SLASET('A', m, m, 0.0_wp, 1.0_wp, imuu, m)
  CALL SGEMM('N', 'T', m, m, k, -1.0_wp, u, ldu, u, ldu, 1.0_wp, imuu, m)
  CALL SGEMM('N', 'N', m, k, m, 1.0_wp, imuu, m, ubar, ldu, 0.0_wp, tmpmk, m)
  DO j = 1, k
    sinvj = 1.0_wp / s(j)
    IF (s(j) <= 1.0e-20 * sqrt(smax2)) sinvj = 0.0_wp
    DO i = 1, m
      tmpmk(i, j) = tmpmk(i, j) * sinvj
    END DO
  END DO
  CALL SGEMM('N', 'N', m, n, k, 1.0_wp, tmpmk, m, vt, ldvt, 1.0_wp, adb, lda)

  IF (m < n) THEN
    CALL SLASET('A', n, n, 0.0_wp, 1.0_wp, imvv, n)
    CALL SGEMM('N', 'T', n, n, k, -1.0_wp, v, n, v, n, 1.0_wp, imvv, n)
    CALL SGEMM('N', 'N', k, n, n, 1.0_wp, vtbar, ldvt, imvv, n, 0.0_wp, tmpkn, k)
    DO j = 1, k
      sinvj = 1.0_wp / s(j)
      IF (s(j) <= 1.0e-20 * sqrt(smax2)) sinvj = 0.0_wp
      DO i = 1, n
        tmpkn(j, i) = tmpkn(j, i) * sinvj
      END DO
    END DO
    CALL SGEMM('N', 'N', m, n, k, 1.0_wp, u, ldu, tmpkn, k, 1.0_wp, adb, lda)
  END IF

  DEALLOCATE(v, vbar, tmpkk, tmpkk2, skewu, skewv, bmid, imuu, imvv, tmpmk, tmpkn)

END SUBROUTINE SGESDD_GILES_REV1
