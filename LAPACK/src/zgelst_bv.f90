!  ZGELST_BV: Vector reverse for DGELS — one DGELS; per-direction adjoint.
!  Handles all 4 TRANS/dimension cases.
!
!  =====================================================================
SUBROUTINE ZGELST_BV(trans, m, n, nrhs, a, adb, lda, b, bdb, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)

  LOGICAL :: notran, overdetermined
  INTEGER :: lwk, info_q, info_t, idir, i, j, sol_dim, rhs_dim, mn
  DOUBLE COMPLEX :: wq(1)
  DOUBLE COMPLEX, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: r(:,:), y(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: w(:,:), bbar(:,:), atmp(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: xbar(:,:), p(:,:), v(:,:), t(:,:)

  EXTERNAL :: ZGELST, ZGEMM, ZTRTRS

  info = 0
  mn = MAX(m, n)
  notran = (trans == 'N' .OR. trans == 'n')

  IF (notran) THEN
    sol_dim = n
    rhs_dim = m
    overdetermined = (m >= n)
  ELSE
    sol_dim = m
    rhs_dim = n
    overdetermined = (m < n)
  END IF

  ALLOCATE(a_save(lda, n), b_save(ldb, nrhs))
  DO j = 1, n
    DO i = 1, m
      a_save(i, j) = a(i, j)
    END DO
  END DO
  DO j = 1, nrhs
    DO i = 1, mn
      b_save(i, j) = b(i, j)
    END DO
  END DO

  CALL ZGELST(trans, m, n, nrhs, a, lda, b, ldb, wq, -1, info_q)
  IF (info_q /= 0) THEN
    info = info_q; DEALLOCATE(a_save, b_save); RETURN
  END IF
  lwk = MAX(1, NINT(DBLE(wq(1))))
  ALLOCATE(work(lwk))
  CALL ZGELST(trans, m, n, nrhs, a, lda, b, ldb, work, lwk, info)
  DEALLOCATE(work)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save); RETURN
  END IF

  IF (overdetermined) THEN

    ALLOCATE(r(rhs_dim, nrhs))
    DO j = 1, nrhs
      DO i = 1, rhs_dim
        r(i, j) = b_save(i, j)
      END DO
    END DO
    IF (notran) THEN
      CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), a_save, lda, b, ldb, &
                  (1.0d0,0.0d0), r, m)
    ELSE
      CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), a_save, lda, b, ldb, &
                  (1.0d0,0.0d0), r, n)
    END IF

    DEALLOCATE(b_save)

    DO idir = 1, ndir
      IF (notran) THEN
        ALLOCATE(w(n, nrhs), bbar(m, nrhs), atmp(lda, n))
        DO j = 1, nrhs
          DO i = 1, n
            w(i, j) = bdb(idir, i, j)
          END DO
        END DO
        CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, w, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, r, w, bbar, atmp); RETURN
        END IF
        CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, w, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, r, w, bbar, atmp); RETURN
        END IF
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, w, n, &
                    (0.0d0,0.0d0), bbar, m)
        CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), bbar, m, b, ldb, &
                    (0.0d0,0.0d0), atmp, lda)
        CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), r, m, w, n, &
                    (1.0d0,0.0d0), atmp, lda)
        DO j = 1, n
          DO i = 1, m
            adb(idir, i, j) = atmp(i, j)
          END DO
        END DO
        DO j = 1, nrhs
          DO i = 1, m
            bdb(idir, i, j) = bbar(i, j)
          END DO
          DO i = m + 1, ldb
            bdb(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(w, bbar, atmp)
      ELSE
        ALLOCATE(w(m, nrhs), v(n, nrhs), atmp(lda, n))
        DO j = 1, nrhs
          DO i = 1, m
            w(i, j) = bdb(idir, i, j)
          END DO
        END DO
        CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, w, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, r, w, v, atmp); RETURN
        END IF
        CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, w, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, r, w, v, atmp); RETURN
        END IF
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, w, m, &
                    (0.0d0,0.0d0), v, n)
        CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), b, ldb, v, n, &
                    (0.0d0,0.0d0), atmp, lda)
        CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), w, m, r, n, &
                    (1.0d0,0.0d0), atmp, lda)
        DO j = 1, n
          DO i = 1, m
            adb(idir, i, j) = atmp(i, j)
          END DO
        END DO
        DO j = 1, nrhs
          DO i = 1, n
            bdb(idir, i, j) = v(i, j)
          END DO
          DO i = n + 1, ldb
            bdb(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(w, v, atmp)
      END IF
    END DO

    DEALLOCATE(a_save, r)

  ELSE

    IF (notran) THEN
      ALLOCATE(y(m, nrhs))
      DO j = 1, nrhs
        DO i = 1, m
          y(i, j) = b_save(i, j)
        END DO
      END DO
      CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, y, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y); RETURN
      END IF
      CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, y, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y); RETURN
      END IF
    ELSE
      ALLOCATE(y(n, nrhs))
      DO j = 1, nrhs
        DO i = 1, n
          y(i, j) = b_save(i, j)
        END DO
      END DO
      CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, y, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y); RETURN
      END IF
      CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, y, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y); RETURN
      END IF
    END IF

    DEALLOCATE(b_save)

    DO idir = 1, ndir
      IF (notran) THEN
        ALLOCATE(xbar(n, nrhs), p(m, nrhs), v(n, nrhs), t(n, nrhs), atmp(lda, n))
        DO j = 1, nrhs
          DO i = 1, n
            xbar(i, j) = bdb(idir, i, j)
          END DO
        END DO
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, xbar, n, &
                    (0.0d0,0.0d0), p, m)
        CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, p, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, y, xbar, p, v, t, atmp); RETURN
        END IF
        CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, p, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, y, xbar, p, v, t, atmp); RETURN
        END IF
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, p, m, &
                    (0.0d0,0.0d0), v, n)
        DO j = 1, nrhs
          DO i = 1, n
            t(i, j) = xbar(i, j) - v(i, j)
          END DO
        END DO
        CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), p, m, b, ldb, &
                    (0.0d0,0.0d0), atmp, lda)
        CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), y, m, t, n, &
                    (1.0d0,0.0d0), atmp, lda)
        DO j = 1, n
          DO i = 1, m
            adb(idir, i, j) = atmp(i, j)
          END DO
        END DO
        DO j = 1, nrhs
          DO i = 1, m
            bdb(idir, i, j) = p(i, j)
          END DO
          DO i = m + 1, ldb
            bdb(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(xbar, p, v, t, atmp)
      ELSE
        ALLOCATE(xbar(m, nrhs), p(n, nrhs), v(m, nrhs), t(m, nrhs), atmp(lda, n))
        DO j = 1, nrhs
          DO i = 1, m
            xbar(i, j) = bdb(idir, i, j)
          END DO
        END DO
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, xbar, m, &
                    (0.0d0,0.0d0), p, n)
        CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, p, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, y, xbar, p, v, t, atmp); RETURN
        END IF
        CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, p, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, y, xbar, p, v, t, atmp); RETURN
        END IF
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, p, n, &
                    (0.0d0,0.0d0), v, m)
        DO j = 1, nrhs
          DO i = 1, m
            t(i, j) = xbar(i, j) - v(i, j)
          END DO
        END DO
        CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), b, ldb, p, n, &
                    (0.0d0,0.0d0), atmp, lda)
        CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), t, m, y, n, &
                    (1.0d0,0.0d0), atmp, lda)
        DO j = 1, n
          DO i = 1, m
            adb(idir, i, j) = atmp(i, j)
          END DO
        END DO
        DO j = 1, nrhs
          DO i = 1, n
            bdb(idir, i, j) = p(i, j)
          END DO
          DO i = n + 1, ldb
            bdb(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(xbar, p, v, t, atmp)
      END IF
    END DO

    DEALLOCATE(a_save, y)

  END IF

END SUBROUTINE ZGELST_BV
