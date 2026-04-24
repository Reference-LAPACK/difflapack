!  ZGESDD_B: Reverse-mode (VJP) for complex thin SVD, ZGESDD JOBZ='S'.
!
!  Primal on an internal copy of A; user A unchanged.  Outputs U, S, VT match ZGESDD(A).
!  Cotangents: SBAR (K), UBAR (M×K), VTBAR (K×N).  Returns ADB = bar{A} (M×N).
!
!  Uses the same complex thin-SVD pullback core as ZGESVD_B (skew-Hermitian blocks,
!  E_ij = σ_i^2 − σ_j^2) but with primal factorization via LAPACK ZGESDD.
!
!  IWORK must have dimension at least 8*min(M,N).  RWORK per LAPACK ZGESDD.
!
!  Body: ZGESDD_GILES_REV1 (also used by ZGESDD_BV; *_giles_bv does not call *_B).
!
!  =====================================================================
SUBROUTINE ZGESDD_B(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: s(*)
  DOUBLE PRECISION, INTENT(IN) :: sbar(*)
  COMPLEX*16, INTENT(OUT) :: u(ldu, *), vt(ldvt, *)
  COMPLEX*16, INTENT(IN) :: ubar(ldu, *), vtbar(ldvt, *)
  COMPLEX*16, INTENT(INOUT) :: work(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*)

  LOGICAL :: lsame
  EXTERNAL :: LSAME, ZGESDD_GILES_REV1

  info = 0
  IF (m < 0 .OR. n < 0) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'S')) THEN
    info = -2
    RETURN
  END IF

  CALL ZGESDD_GILES_REV1(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info)

END SUBROUTINE ZGESDD_B

!  =====================================================================
SUBROUTINE ZGESDD_GILES_REV1(jobz, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, rwork, iwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  COMPLEX*16, INTENT(IN) :: a(lda, *)
  COMPLEX*16, INTENT(OUT) :: adb(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: s(*)
  DOUBLE PRECISION, INTENT(IN) :: sbar(*)
  COMPLEX*16, INTENT(OUT) :: u(ldu, *), vt(ldvt, *)
  COMPLEX*16, INTENT(IN) :: ubar(ldu, *), vtbar(ldvt, *)
  COMPLEX*16, INTENT(INOUT) :: work(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*)

  INTEGER :: i, j, k, lwopt, info_sv
  DOUBLE PRECISION :: den, eps_sep, smax2, sinvj
  COMPLEX*16, ALLOCATABLE :: acopy(:, :), v(:, :)
  COMPLEX*16, ALLOCATABLE :: tmpkk(:, :), uhgU(:, :), vhgV(:, :), ret(:, :)
  COMPLEX*16, ALLOCATABLE :: imuu(:, :), tmpmk(:, :), tmpmk2(:, :), tmpkn(:, :), sinvt(:, :)
  LOGICAL :: have_u, have_v, add_phase_term
  EXTERNAL :: ZGESDD, ZGEMM, ZLACPY, ZLASET

  COMPLEX*16, PARAMETER :: czero = (0.0d0, 0.0d0), cone = (1.0d0, 0.0d0)
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

  info = 0

  k = min(m, n)
  CALL ZLASET('A', m, n, czero, czero, adb, lda)

  ALLOCATE(acopy(lda, n))
  CALL ZLACPY('A', m, n, a, lda, acopy, lda)

  CALL ZGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, rwork, iwork, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(acopy)
    RETURN
  END IF
  lwopt = INT(DBLE(work(1)))
  IF (lwork < lwopt) THEN
    info = -3
    work(1) = DCMPLX(DBLE(lwopt), 0.0d0)
    DEALLOCATE(acopy)
    RETURN
  END IF

  CALL ZLACPY('A', m, n, a, lda, acopy, lda)
  CALL ZGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info_sv)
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

  ALLOCATE(v(n, k), tmpkk(k, k), uhgU(k, k), vhgV(k, k), ret(k, k))
  ALLOCATE(imuu(m, m), tmpmk(m, k), tmpmk2(m, k), tmpkn(k, n), sinvt(k, n))

  DO j = 1, k
    DO i = 1, n
      v(i, j) = DCONJG(vt(j, i))
    END DO
  END DO

  CALL ZGEMM('C', 'N', k, k, m, cone, u, ldu, ubar, ldu, czero, tmpkk, k)
  DO j = 1, k
    DO i = 1, k
      uhgU(i, j) = tmpkk(i, j) - DCONJG(tmpkk(j, i))
    END DO
  END DO

  CALL ZGEMM('N', 'C', k, k, n, cone, vt, ldvt, vtbar, ldvt, czero, tmpkk, k)
  DO j = 1, k
    DO i = 1, k
      vhgV(i, j) = tmpkk(i, j) - DCONJG(tmpkk(j, i))
    END DO
  END DO

  have_u = .FALSE.
  have_v = .FALSE.
  DO j = 1, k
    DO i = 1, m
      IF (CDABS(ubar(i, j)) > 1.0d-300) have_u = .TRUE.
    END DO
  END DO
  DO j = 1, n
    DO i = 1, k
      IF (CDABS(vtbar(i, j)) > 1.0d-300) have_v = .TRUE.
    END DO
  END DO
  add_phase_term = have_u .AND. have_v

  DO j = 1, k
    DO i = 1, k
      IF (i /= j) THEN
        den = s(i) * s(i) - s(j) * s(j)
        IF (ABS(den) <= eps_sep) THEN
          info = 2
          DEALLOCATE(v, tmpkk, uhgU, vhgV, ret, imuu, tmpmk, tmpmk2, tmpkn, sinvt)
          RETURN
        END IF
        ret(i, j) = (uhgU(i, j) * s(j) + s(i) * vhgV(i, j)) / den
      ELSE
        ret(i, i) = s(i) * (uhgU(i, i) + vhgV(i, i))
      END IF
    END DO
  END DO

  DO i = 1, k
    ret(i, i) = ret(i, i) + DCMPLX(sbar(i), 0.0d0)
  END DO
  IF (add_phase_term) THEN
    DO i = 1, k
      IF (s(i) > 1.0d-30 * sqrt(smax2)) THEN
        ret(i, i) = ret(i, i) + uhgU(i, i) / (2.0d0 * DCMPLX(s(i), 0.0d0))
      END IF
    END DO
  END IF

  IF (m > n) THEN
    CALL ZGEMM('N', 'N', m, k, k, cone, u, ldu, ret, k, czero, tmpmk, m)
    CALL ZLASET('A', m, m, czero, cone, imuu, m)
    CALL ZGEMM('N', 'C', m, m, k, -cone, u, ldu, u, ldu, cone, imuu, m)
    CALL ZGEMM('N', 'N', m, k, m, cone, imuu, m, ubar, ldu, czero, tmpmk2, m)
    DO j = 1, k
      sinvj = 1.0_wp / s(j)
      IF (s(j) <= 1.0d-30 * sqrt(smax2)) sinvj = 0.0_wp
      DO i = 1, m
        tmpmk2(i, j) = tmpmk2(i, j) * sinvj
      END DO
    END DO
    DO j = 1, k
      DO i = 1, m
        tmpmk(i, j) = tmpmk(i, j) + tmpmk2(i, j)
      END DO
    END DO
    CALL ZGEMM('N', 'N', m, n, k, cone, tmpmk, m, vt, ldvt, czero, adb, lda)
  ELSE IF (m < n) THEN
    CALL ZGEMM('N', 'N', k, n, k, cone, ret, k, vt, ldvt, czero, tmpkn, k)
    DO j = 1, n
      DO i = 1, k
        sinvj = 1.0_wp / s(i)
        IF (s(i) <= 1.0d-30 * sqrt(smax2)) sinvj = 0.0_wp
        sinvt(i, j) = vtbar(i, j) * sinvj
      END DO
    END DO
    DO j = 1, n
      DO i = 1, k
        tmpkn(i, j) = tmpkn(i, j) + sinvt(i, j)
      END DO
    END DO
    CALL ZGEMM('N', 'N', k, k, n, cone, sinvt, k, v, n, czero, tmpkk, k)
    CALL ZGEMM('N', 'N', k, n, k, -cone, tmpkk, k, vt, ldvt, cone, tmpkn, k)
    CALL ZGEMM('N', 'N', m, n, k, cone, u, ldu, tmpkn, k, czero, adb, lda)
  ELSE
    CALL ZGEMM('N', 'N', m, k, k, cone, u, ldu, ret, k, czero, tmpmk, m)
    CALL ZGEMM('N', 'N', m, n, k, cone, tmpmk, m, vt, ldvt, czero, adb, lda)
  END IF

  DEALLOCATE(v, tmpkk, uhgU, vhgV, ret, imuu, tmpmk, tmpmk2, tmpkn, sinvt)

END SUBROUTINE ZGESDD_GILES_REV1
