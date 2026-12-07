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
  DOUBLE PRECISION, ALLOCATABLE :: proj_u(:, :), proj_v(:, :), tmp_kk(:, :)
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
      omegau(i, j) = -(s(j) * g(i, j) + s(i) * g(j, i)) / den
      omegav(i, j) = -(s(i) * g(i, j) + s(j) * g(j, i)) / den
    END DO
  END DO

  CALL DGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, omegau, k, 0.0_wp, du, ldu)
  CALL DGEMM('N', 'N', k, n, k, -1.0_wp, omegav, k, vt, ldvt, 0.0_wp, dvt, ldvt)

  DEALLOCATE(tmp_kn, g, omegau, omegav)

  IF (m > k) THEN
    ALLOCATE(proj_u(m, k), tmp_kk(k, k))
    CALL DGEMM('N', 'N', m, k, n, 1.0_wp, ad, lda, v, n, 0.0_wp, proj_u, m)
    DO i = 1, k
      IF (s(i) > 0.0_wp) THEN
        DO j = 1, m
          proj_u(j, i) = proj_u(j, i) / s(i)
        END DO
      END IF
    END DO
    CALL DGEMM('T', 'N', k, k, m, 1.0_wp, u, ldu, proj_u, m, 0.0_wp, tmp_kk, k)
    CALL DGEMM('N', 'N', m, k, k, -1.0_wp, u, ldu, tmp_kk, k, 1.0_wp, proj_u, m)
    DO j = 1, k
      DO i = 1, m
        du(i, j) = du(i, j) + proj_u(i, j)
      END DO
    END DO
    DEALLOCATE(proj_u, tmp_kk)
  END IF

  IF (n > k) THEN
    ALLOCATE(proj_v(n, k), tmp_kk(k, k))
    CALL DGEMM('T', 'N', n, k, m, 1.0_wp, ad, lda, u, ldu, 0.0_wp, proj_v, n)
    DO i = 1, k
      IF (s(i) > 0.0_wp) THEN
        DO j = 1, n
          proj_v(j, i) = proj_v(j, i) / s(i)
        END DO
      END IF
    END DO
    CALL DGEMM('T', 'N', k, k, n, 1.0_wp, v, n, proj_v, n, 0.0_wp, tmp_kk, k)
    CALL DGEMM('N', 'N', n, k, k, -1.0_wp, v, n, tmp_kk, k, 1.0_wp, proj_v, n)
    DO j = 1, k
      DO i = 1, n
        dvt(j, i) = dvt(j, i) + proj_v(i, j)
      END DO
    END DO
    DEALLOCATE(proj_v, tmp_kk)
  END IF

  DEALLOCATE(v)

END SUBROUTINE DGESDD_D
