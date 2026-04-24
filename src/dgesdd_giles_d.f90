!  DGESDD_D: Forward-mode tangent for real thin SVD via DGESDD (divide-and-conquer).
!
!  Primal (LAPACK):  A = U * diag(S) * VT   with  VT = V^T,  k = min(M,N).
!
!  Supported:  JOBZ = 'S'  (first K columns of U, first K rows of VT).
!
!  Distinct singular values; see docs/DERIVATIVES.md (SVD).
!
!  On exit, A is **unchanged** (internal copy for DGESDD).  AD is read-only.
!
!  IWORK must have dimension at least 8*min(M,N) (LAPACK requirement).
!
!  =====================================================================
SUBROUTINE DGESDD_D(jobz, m, n, a, ad, lda, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, iwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, ldu, ldvt, lwork
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: s(*), sd(*)
  DOUBLE PRECISION, INTENT(OUT) :: u(ldu, *), du(ldu, *), vt(ldvt, *), dvt(ldvt, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  INTEGER :: i, j, k, lwopt, info_sv
  DOUBLE PRECISION :: den, eps_sep, smax2
  DOUBLE PRECISION, ALLOCATABLE :: acopy(:, :), v(:, :), tmp_kn(:, :), g(:, :), omegau(:, :), omegav(:, :)
  LOGICAL :: lsame
  EXTERNAL :: DGESDD, DGEMM, DLACPY, LSAME

  INTEGER, PARAMETER :: wp = KIND(1.0d0)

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
  ALLOCATE(acopy(lda, n))
  CALL DLACPY('A', m, n, a, lda, acopy, lda)

  CALL DGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, -1, iwork, info_sv)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(acopy)
    RETURN
  END IF
  lwopt = INT(work(1))
  IF (lwork == -1) THEN
    info = 0
    DEALLOCATE(acopy)
    RETURN
  END IF
  IF (lwork < lwopt) THEN
    info = -16
    work(1) = DBLE(lwopt)
    DEALLOCATE(acopy)
    RETURN
  END IF

  CALL DLACPY('A', m, n, a, lda, acopy, lda)
  CALL DGESDD(jobz, m, n, acopy, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info_sv)
  DEALLOCATE(acopy)
  IF (info_sv /= 0) THEN
    info = info_sv
    RETURN
  END IF

  ALLOCATE(v(n, k), tmp_kn(k, n), g(k, k), omegau(k, k), omegav(k, k))

  DO j = 1, k
    DO i = 1, n
      v(i, j) = vt(j, i)
    END DO
  END DO

  CALL DGEMM('T', 'N', k, n, m, 1.0_wp, u, ldu, ad, lda, 0.0_wp, tmp_kn, k)
  CALL DGEMM('N', 'N', k, k, n, 1.0_wp, tmp_kn, k, v, n, 0.0_wp, g, k)

  DO i = 1, k
    sd(i) = g(i, i)
  END DO

  IF (k == 0) THEN
    DEALLOCATE(v, tmp_kn, g, omegau, omegav)
    RETURN
  END IF

  smax2 = s(1) * s(1)
  IF (k > 1 .AND. s(k) > 0.0_wp) THEN
    smax2 = max(smax2, s(k) * s(k))
  END IF
  eps_sep = max(1.0d-14 * smax2, 1.0d-200)

  omegau = 0.0_wp
  omegav = 0.0_wp
  DO j = 1, k
    DO i = 1, k
      IF (i == j) CYCLE
      den = s(i) * s(i) - s(j) * s(j)
      IF (ABS(den) <= eps_sep) THEN
        info = 2
        DEALLOCATE(v, tmp_kn, g, omegau, omegav)
        RETURN
      END IF
      omegau(i, j) = (s(j) * g(i, j) + s(i) * g(j, i)) / den
      omegav(i, j) = (s(i) * g(j, i) + s(j) * g(i, j)) / den
    END DO
  END DO

  CALL DGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, omegau, k, 0.0_wp, du, ldu)
  CALL DGEMM('N', 'N', k, n, k, -1.0_wp, omegav, k, vt, ldvt, 0.0_wp, dvt, ldvt)

  DEALLOCATE(v, tmp_kn, g, omegau, omegav)

END SUBROUTINE DGESDD_D
