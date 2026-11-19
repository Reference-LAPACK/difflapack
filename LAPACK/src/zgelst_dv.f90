!  ZGELST_DV: Vector forward for DGELS — one DGELS; per-direction derivative.
!  Handles all 4 TRANS/dimension cases.
!
!  =====================================================================
SUBROUTINE ZGELST_DV(trans, m, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  LOGICAL :: notran, overdetermined
  INTEGER :: lwk, info_q, info_t, idir, i, j, sol_dim, rhs_dim, mn
  DOUBLE COMPLEX :: wq(1)
  DOUBLE COMPLEX, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: r(:,:), y(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: ad_dir(:,:), bd_dir(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: rhs_arr(:,:), z(:,:), f(:,:)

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

    ALLOCATE(ad_dir(lda, n), bd_dir(ldb, nrhs))

    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, m
          ad_dir(i, j) = ad(idir, i, j)
        END DO
      END DO
      DO j = 1, nrhs
        DO i = 1, mn
          bd_dir(i, j) = bd(idir, i, j)
        END DO
      END DO

      IF (notran) THEN
        CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), ad_dir, lda, b, ldb, &
                    (1.0d0,0.0d0), bd_dir, ldb)
        ALLOCATE(rhs_arr(n, nrhs))
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, bd_dir, ldb, &
                    (0.0d0,0.0d0), rhs_arr, n)
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), ad_dir, lda, r, m, &
                    (1.0d0,0.0d0), rhs_arr, n)
        CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, rhs_arr, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, r, ad_dir, bd_dir, rhs_arr); RETURN
        END IF
        CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, rhs_arr, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, r, ad_dir, bd_dir, rhs_arr); RETURN
        END IF
        DO j = 1, nrhs
          DO i = 1, n
            bd(idir, i, j) = rhs_arr(i, j)
          END DO
          DO i = n + 1, ldb
            bd(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(rhs_arr)
      ELSE
        ALLOCATE(f(n, nrhs))
        DO j = 1, nrhs
          DO i = 1, n
            f(i, j) = bd_dir(i, j)
          END DO
        END DO
        CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), ad_dir, lda, b, ldb, &
                    (1.0d0,0.0d0), f, n)
        ALLOCATE(rhs_arr(m, nrhs))
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, f, n, &
                    (0.0d0,0.0d0), rhs_arr, m)
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), ad_dir, lda, r, n, &
                    (1.0d0,0.0d0), rhs_arr, m)
        CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, rhs_arr, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, r, ad_dir, bd_dir, f, rhs_arr); RETURN
        END IF
        CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, rhs_arr, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, r, ad_dir, bd_dir, f, rhs_arr); RETURN
        END IF
        DO j = 1, nrhs
          DO i = 1, m
            bd(idir, i, j) = rhs_arr(i, j)
          END DO
          DO i = m + 1, ldb
            bd(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(f, rhs_arr)
      END IF
    END DO

    DEALLOCATE(a_save, b_save, r, ad_dir, bd_dir)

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

    ALLOCATE(ad_dir(lda, n), bd_dir(ldb, nrhs))

    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, m
          ad_dir(i, j) = ad(idir, i, j)
        END DO
      END DO
      DO j = 1, nrhs
        DO i = 1, mn
          bd_dir(i, j) = bd(idir, i, j)
        END DO
      END DO

      IF (notran) THEN
        ALLOCATE(z(n, nrhs))
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), ad_dir, lda, y, m, &
                    (0.0d0,0.0d0), z, n)
        ALLOCATE(f(m, nrhs))
        DO j = 1, nrhs
          DO i = 1, m
            f(i, j) = bd_dir(i, j)
          END DO
        END DO
        CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), ad_dir, lda, b, ldb, &
                    (1.0d0,0.0d0), f, m)
        CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), a_save, lda, z, n, &
                    (1.0d0,0.0d0), f, m)
        CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, f, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, y, ad_dir, bd_dir, z, f); RETURN
        END IF
        CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, f, m, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, y, ad_dir, bd_dir, z, f); RETURN
        END IF
        CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, f, m, &
                    (1.0d0,0.0d0), z, n)
        DO j = 1, nrhs
          DO i = 1, n
            bd(idir, i, j) = z(i, j)
          END DO
          DO i = n + 1, ldb
            bd(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(z, f)
      ELSE
        ALLOCATE(z(m, nrhs))
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), ad_dir, lda, y, n, &
                    (0.0d0,0.0d0), z, m)
        ALLOCATE(f(n, nrhs))
        DO j = 1, nrhs
          DO i = 1, n
            f(i, j) = bd_dir(i, j)
          END DO
        END DO
        CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), ad_dir, lda, b, ldb, &
                    (1.0d0,0.0d0), f, n)
        CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), a_save, lda, z, m, &
                    (1.0d0,0.0d0), f, n)
        CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, f, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, y, ad_dir, bd_dir, z, f); RETURN
        END IF
        CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, f, n, info_t)
        IF (info_t /= 0) THEN
          info = info_t; DEALLOCATE(a_save, b_save, y, ad_dir, bd_dir, z, f); RETURN
        END IF
        CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, f, n, &
                    (1.0d0,0.0d0), z, m)
        DO j = 1, nrhs
          DO i = 1, m
            bd(idir, i, j) = z(i, j)
          END DO
          DO i = m + 1, ldb
            bd(idir, i, j) = (0.0d0,0.0d0)
          END DO
        END DO
        DEALLOCATE(z, f)
      END IF
    END DO

    DEALLOCATE(a_save, b_save, y, ad_dir, bd_dir)

  END IF

END SUBROUTINE ZGELST_DV
