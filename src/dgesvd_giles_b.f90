!  DGESVD_B: Reverse-mode (VJP) for real thin SVD, DGESVD JOBU=JOBVT='S'.
!
!  Primal on internal copy of A; user A unchanged.  Outputs U, S, VT match DGESVD(A).
!  Cotangents: SBAR (K), UBAR (M×K), VTBAR (K×N).  Returns ADB = bar{A} (M×N).
!
!  Townsend (2016) low-rank pullback; see docs/DERIVATIVES.md.
!
!  Implementation body is DGESVD_GILES_REV1 (also used by DGESVD_BV; *_giles_bv
!  does not call the public *_B entry point).
!
!  =====================================================================
SUBROUTINE DGESVD_B(jobu, jobvt, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobu, jobvt
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: s(*)
  DOUBLE PRECISION, INTENT(IN) :: sbar(*)
  DOUBLE PRECISION, INTENT(OUT) :: u(ldu, *), vt(ldvt, *)
  DOUBLE PRECISION, INTENT(IN) :: ubar(ldu, *), vtbar(ldvt, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  LOGICAL :: lsame
  EXTERNAL :: LSAME, DGESVD_GILES_REV1

  info = 0
  IF (m < 0 .OR. n < 0) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. (LSAME(jobu, 'S') .AND. LSAME(jobvt, 'S'))) THEN
    info = -2
    RETURN
  END IF

  CALL DGESVD_GILES_REV1(jobu, jobvt, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info)

END SUBROUTINE DGESVD_B

!  =====================================================================
!  DGESVD_GILES_REV1: One-direction thin-SVD pullback (JOBU=JOBVT='S').
!  Caller must validate job flags and dimensions; lwork must suffice.
!  =====================================================================
SUBROUTINE DGESVD_GILES_REV1(jobu, jobvt, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobu, jobvt
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: s(*)
  DOUBLE PRECISION, INTENT(IN) :: sbar(*)
  DOUBLE PRECISION, INTENT(OUT) :: u(ldu, *), vt(ldvt, *)
  DOUBLE PRECISION, INTENT(IN) :: ubar(ldu, *), vtbar(ldvt, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  INTEGER :: i, j, k, lwopt, info_sv
  DOUBLE PRECISION :: den, eps_sep, smax2, sinvj
  DOUBLE PRECISION, ALLOCATABLE :: acopy(:, :), v(:, :), vbar(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: tmpkk(:, :), tmpkk2(:, :), skewu(:, :), skewv(:, :), bmid(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: imuu(:, :), imvv(:, :), tmpmk(:, :), tmpkn(:, :)
  EXTERNAL :: DGESVD, DGEMM, DLACPY, DLASET

  INTEGER, PARAMETER :: wp = KIND(1.0d0)

  info = 0

  k = min(m, n)
  CALL DLASET('A', m, n, 0.0_wp, 0.0_wp, adb, lda)

  ALLOCATE(acopy(lda, n))
  CALL DLACPY('A', m, n, a, lda, acopy, lda)

  CALL DGESVD(jobu, jobvt, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(acopy)
    RETURN
  END IF
  lwopt = INT(work(1))
  IF (lwork < lwopt) THEN
    info = -3
    work(1) = DBLE(lwopt)
    DEALLOCATE(acopy)
    RETURN
  END IF

  CALL DLACPY('A', m, n, a, lda, acopy, lda)
  CALL DGESVD(jobu, jobvt, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, lwork, info_sv)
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
  eps_sep = max(1.0d-14 * smax2, 1.0d-200)

  ALLOCATE(v(n, k), vbar(n, k), tmpkk(k, k), tmpkk2(k, k), skewu(k, k), skewv(k, k), bmid(k, k))
  ALLOCATE(imuu(m, m), imvv(n, n), tmpmk(m, k), tmpkn(k, n))

  DO j = 1, k
    DO i = 1, n
      v(i, j) = vt(j, i)
      vbar(i, j) = vtbar(j, i)
    END DO
  END DO

  CALL DGEMM('T', 'N', k, k, m, 1.0_wp, u, ldu, ubar, ldu, 0.0_wp, tmpkk, k)
  DO j = 1, k
    DO i = 1, k
      skewu(i, j) = tmpkk(i, j) - tmpkk(j, i)
    END DO
  END DO

  CALL DGEMM('T', 'N', k, k, n, 1.0_wp, v, n, vbar, n, 0.0_wp, tmpkk, k)
  CALL DGEMM('N', 'N', k, k, n, 1.0_wp, vtbar, ldvt, v, n, 0.0_wp, tmpkk2, k)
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

  CALL DGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, bmid, k, 0.0_wp, tmpmk, m)
  CALL DGEMM('N', 'N', m, n, k, 1.0_wp, tmpmk, m, vt, ldvt, 1.0_wp, adb, lda)

  DO j = 1, k
    DO i = 1, k
      IF (i == j) THEN
        bmid(i, j) = sbar(i)
      ELSE
        bmid(i, j) = 0.0_wp
      END IF
    END DO
  END DO
  CALL DGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, bmid, k, 0.0_wp, tmpmk, m)
  CALL DGEMM('N', 'N', m, n, k, 1.0_wp, tmpmk, m, vt, ldvt, 1.0_wp, adb, lda)

  CALL DLASET('A', m, m, 0.0_wp, 1.0_wp, imuu, m)
  CALL DGEMM('N', 'T', m, m, k, -1.0_wp, u, ldu, u, ldu, 1.0_wp, imuu, m)
  CALL DGEMM('N', 'N', m, k, m, 1.0_wp, imuu, m, ubar, ldu, 0.0_wp, tmpmk, m)
  DO j = 1, k
    sinvj = 1.0_wp / s(j)
    IF (s(j) <= 1.0d-30 * sqrt(smax2)) sinvj = 0.0_wp
    DO i = 1, m
      tmpmk(i, j) = tmpmk(i, j) * sinvj
    END DO
  END DO
  CALL DGEMM('N', 'N', m, n, k, 1.0_wp, tmpmk, m, vt, ldvt, 1.0_wp, adb, lda)

  IF (m < n) THEN
    CALL DLASET('A', n, n, 0.0_wp, 1.0_wp, imvv, n)
    CALL DGEMM('N', 'T', n, n, k, -1.0_wp, v, n, v, n, 1.0_wp, imvv, n)
    CALL DGEMM('N', 'N', k, n, n, 1.0_wp, vtbar, ldvt, imvv, n, 0.0_wp, tmpkn, k)
    DO j = 1, k
      sinvj = 1.0_wp / s(j)
      IF (s(j) <= 1.0d-30 * sqrt(smax2)) sinvj = 0.0_wp
      DO i = 1, n
        tmpkn(j, i) = tmpkn(j, i) * sinvj
      END DO
    END DO
    CALL DGEMM('N', 'N', m, n, k, 1.0_wp, u, ldu, tmpkn, k, 1.0_wp, adb, lda)
  END IF

  DEALLOCATE(v, vbar, tmpkk, tmpkk2, skewu, skewv, bmid, imuu, imvv, tmpmk, tmpkn)

END SUBROUTINE DGESVD_GILES_REV1
