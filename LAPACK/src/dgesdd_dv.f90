!  DGESDD_DV: Vector forward for DGESDD (JOBZ='S'); one primal, K=min(M,N).
!
!  LDS >= min(M,N): leading dimension of sd(idir, :) rows.
!  IWORK must have dimension at least 8*min(M,N).
!
!  =====================================================================
SUBROUTINE DGESDD_DV(jobz, m, n, lda, nad, lds, a, ad, s, sd, u, du, ldu, vt, dvt, ldvt, work, lwork, iwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: m, n, lda, nad, lds, ldu, ldvt, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, nad)
  DOUBLE PRECISION, INTENT(OUT) :: s(lds), sd(ndir, lds)
  DOUBLE PRECISION, INTENT(OUT) :: u(ldu, lds), du(ndir, ldu, lds), vt(ldvt, n), dvt(ndir, ldvt, n)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  INTEGER :: i, j, idir, k, lwopt, info_sv
  DOUBLE PRECISION :: den, eps_sep, smax2
  DOUBLE PRECISION, ALLOCATABLE :: acopy(:, :), v(:, :), tmp_kn(:, :), g(:, :), omegau(:, :), omegav(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: ad_dir(:, :), du_tmp(:, :), dvt_tmp(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: proj_u(:, :), proj_v(:, :), tmp_kk(:, :)
  LOGICAL :: lsame
  EXTERNAL :: DGESDD, DGEMM, DLACPY, LSAME

  INTEGER, PARAMETER :: wp = KIND(1.0d0)

  info = 0
  IF (m < 0 .OR. n < 0 .OR. ndir < 1) THEN
    info = -4
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'S')) THEN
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
    info = -12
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

  ALLOCATE(v(n, k), tmp_kn(k, n), g(k, k), omegau(k, k), omegav(k, k), du_tmp(m, k), dvt_tmp(k, n))
  DO j = 1, k
    DO i = 1, n
      v(i, j) = vt(j, i)
    END DO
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

  DO idir = 1, ndir
    ALLOCATE(ad_dir(lda, n))
    DO j = 1, n
      DO i = 1, m
        ad_dir(i, j) = ad(idir, i, j)
      END DO
    END DO
    CALL DGEMM('T', 'N', k, n, m, 1.0_wp, u, ldu, ad_dir, lda, 0.0_wp, tmp_kn, k)
    CALL DGEMM('N', 'N', k, k, n, 1.0_wp, tmp_kn, k, v, n, 0.0_wp, g, k)

    DO i = 1, k
      sd(idir, i) = g(i, i)
    END DO

    omegau = 0.0_wp
    omegav = 0.0_wp
    DO j = 1, k
      DO i = 1, k
        IF (i == j) CYCLE
        den = s(i) * s(i) - s(j) * s(j)
        IF (ABS(den) <= eps_sep) THEN
          info = 2
          DEALLOCATE(ad_dir, v, tmp_kn, g, omegau, omegav, du_tmp, dvt_tmp)
          RETURN
        END IF
        omegau(i, j) = -(s(j) * g(i, j) + s(i) * g(j, i)) / den
        omegav(i, j) = -(s(i) * g(i, j) + s(j) * g(j, i)) / den
      END DO
    END DO

    CALL DGEMM('N', 'N', m, k, k, 1.0_wp, u, ldu, omegau, k, 0.0_wp, du_tmp, m)
    CALL DGEMM('N', 'N', k, n, k, -1.0_wp, omegav, k, vt, ldvt, 0.0_wp, dvt_tmp, k)

    IF (m > k) THEN
      ALLOCATE(proj_u(m, k), tmp_kk(k, k))
      CALL DGEMM('N', 'N', m, k, n, 1.0_wp, ad_dir, lda, v, n, 0.0_wp, proj_u, m)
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
          du_tmp(i, j) = du_tmp(i, j) + proj_u(i, j)
        END DO
      END DO
      DEALLOCATE(proj_u, tmp_kk)
    END IF

    IF (n > k) THEN
      ALLOCATE(proj_v(n, k), tmp_kk(k, k))
      CALL DGEMM('T', 'N', n, k, m, 1.0_wp, ad_dir, lda, u, ldu, 0.0_wp, proj_v, n)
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
          dvt_tmp(j, i) = dvt_tmp(j, i) + proj_v(i, j)
        END DO
      END DO
      DEALLOCATE(proj_v, tmp_kk)
    END IF

    DEALLOCATE(ad_dir)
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
  END DO

  DEALLOCATE(v, tmp_kn, g, omegau, omegav, du_tmp, dvt_tmp)

END SUBROUTINE DGESDD_DV
