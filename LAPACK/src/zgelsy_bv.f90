!  ZGELSY_BV: Vector reverse-mode for ZGELSY.
!
!  One primal ZGELSY + one ZGESDD, then per-direction reverse.
!  ADB(ndir, lda, n), BDB(ndir, ldb, nrhs).
!
!  =====================================================================
SUBROUTINE ZGELSY_BV(m, n, nrhs, a, adb, lda, b, bdb, ldb, jpvt, rcond, rank, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: rank, info
  DOUBLE PRECISION, INTENT(IN) :: rcond
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(OUT) :: adb(ndir, lda, n)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(ndir, ldb, nrhs)
  INTEGER, INTENT(INOUT) :: jpvt(*)

  INTEGER :: k, r, i, j, idir, lwk, lwk_sy, info_sv
  DOUBLE COMPLEX :: wq(1)
  DOUBLE PRECISION :: rwork_q(1)
  INTEGER :: iwork_q(1)
  DOUBLE PRECISION, ALLOCATABLE :: rwork(:)
  INTEGER, ALLOCATABLE :: iwork(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_sy(:)
  DOUBLE COMPLEX, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: u(:,:), vt(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: s(:)
  DOUBLE COMPLEX, ALLOCATABLE :: resid(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: w(:,:), bbar(:,:), tmp(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: xbar(:,:), atmp(:,:)

  EXTERNAL :: ZGELSY, ZGESDD, ZGEMM

  info = 0
  k = MIN(m, n)

  ALLOCATE(a_save(lda, n), b_save(ldb, nrhs))
  DO j = 1, n
    DO i = 1, m
      a_save(i, j) = a(i, j)
    END DO
  END DO
  DO j = 1, nrhs
    DO i = 1, m
      b_save(i, j) = b(i, j)
    END DO
  END DO

  ! Run primal via ZGELSY
  CALL ZGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, wq, -1, rwork_sy, info)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  lwk_sy = MAX(1, INT(DBLE(wq(1))))
  ALLOCATE(work(lwk_sy), rwork_sy(2*n))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL ZGELSY(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwk_sy, rwork_sy, info)
  DEALLOCATE(work, rwork_sy)
  IF (info /= 0) THEN
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF
  r = rank

  IF (r == 0) THEN
    DO j = 1, nrhs
      DO i = 1, m
        b(i, j) = 0.0d0
      END DO
    END DO
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, m
          adb(idir, i, j) = 0.0d0
        END DO
      END DO
      DO j = 1, nrhs
        DO i = 1, m
          bdb(idir, i, j) = 0.0d0
        END DO
      END DO
    END DO
    DEALLOCATE(a_save, b_save)
    RETURN
  END IF

  ! Compute SVD of A_orig
  ALLOCATE(u(m, k), vt(k, n), s(k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL ZGESDD('S', m, n, a, lda, s, u, m, vt, k, wq, -1, rwork_q, iwork_q, info_sv)
  lwk = MAX(1, INT(DBLE(wq(1))))
  ALLOCATE(work(lwk), rwork(5*k*k + 7*k), iwork(8*k))
  DO j = 1, n
    DO i = 1, m
      a(i, j) = a_save(i, j)
    END DO
  END DO
  CALL ZGESDD('S', m, n, a, lda, s, u, m, vt, k, work, lwk, rwork, iwork, info_sv)
  DEALLOCATE(work, rwork, iwork)
  IF (info_sv /= 0) THEN
    info = info_sv
    DEALLOCATE(a_save, b_save, u, vt, s)
    RETURN
  END IF

  ! Compute residual
  ALLOCATE(resid(m, nrhs))
  DO j = 1, nrhs
    DO i = 1, m
      resid(i, j) = b_save(i, j)
    END DO
  END DO
  CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0, 0.0d0), a_save, lda, b, ldb, (1.0d0, 0.0d0), resid, m)

  DEALLOCATE(b_save)

  ! Loop over directions
  DO idir = 1, ndir
    ALLOCATE(xbar(n, nrhs), w(n, nrhs), bbar(m, nrhs), tmp(r, nrhs), atmp(lda, n))

    ! Extract X_bar from bdb(idir, 1:n, :)
    DO j = 1, nrhs
      DO i = 1, n
        xbar(i, j) = bdb(idir, i, j)
      END DO
    END DO

    ! W = V_r * S_r^{-2} * V_r^T * X_bar
    CALL ZGEMM('N', 'N', r, nrhs, n, (1.0d0, 0.0d0), vt, k, xbar, n, (0.0d0, 0.0d0), tmp, r)
    DO j = 1, nrhs
      DO i = 1, r
        tmp(i, j) = tmp(i, j) / (s(i) * s(i))
      END DO
    END DO
    CALL ZGEMM('C', 'N', n, nrhs, r, (1.0d0, 0.0d0), vt, k, tmp, r, (0.0d0, 0.0d0), w, n)

    ! B_bar = A_orig * W
    CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0, 0.0d0), a_save, lda, w, n, (0.0d0, 0.0d0), bbar, m)

    ! A_bar = -B_bar * X^T + resid * W^T
    CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0, 0.0d0), bbar, m, b, ldb, (0.0d0, 0.0d0), atmp, lda)
    CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0, 0.0d0), resid, m, w, n, (1.0d0, 0.0d0), atmp, lda)

    ! Store results
    DO j = 1, n
      DO i = 1, m
        adb(idir, i, j) = atmp(i, j)
      END DO
    END DO
    DO j = 1, nrhs
      DO i = 1, m
        bdb(idir, i, j) = bbar(i, j)
      END DO
    END DO

    DEALLOCATE(xbar, w, bbar, tmp, atmp)
  END DO

  ! Zero out B(n+1:m,:)
  DO j = 1, nrhs
    DO i = n + 1, m
      b(i, j) = 0.0d0
    END DO
  END DO

  DEALLOCATE(a_save, resid, u, vt, s)

END SUBROUTINE ZGELSY_BV
