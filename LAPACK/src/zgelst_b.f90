!  ZGELST_B: Reverse-mode adjoint for DGELS (least squares via QR/LQ).
!
!  Handles all 4 cases:
!    TRANS='N', m>=n: overdetermined LS  (QR factorization)
!    TRANS='N', m<n:  underdetermined min-norm (LQ factorization)
!    TRANS='T', m>=n: underdetermined min-norm of A^T (QR factorization)
!    TRANS='T', m<n:  overdetermined LS of A^T (LQ factorization)
!
!  On entry BDB(1:sol_dim,:) holds X_bar; on exit BDB holds B_bar.
!  ADB is overwritten with A_bar.
!
!  =====================================================================
SUBROUTINE ZGELST_B(trans, m, n, nrhs, a, adb, lda, b, bdb, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(OUT) :: adb(lda, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: bdb(ldb, *)

  LOGICAL :: notran, overdetermined
  INTEGER :: lwk, info_q, info_t, i, j, sol_dim, rhs_dim, mn
  DOUBLE COMPLEX :: wq(1)
  DOUBLE COMPLEX, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: r(:,:), w(:,:), bbar(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: xbar(:,:), y(:,:), p(:,:), u(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: v(:,:), t(:,:)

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
      ! Case 1: TRANS='N', m>=n — overdetermined LS
      ! W = (R^TR)^{-1} X_bar; B_bar = A W; A_bar = -B_bar X^T + r W^T

      CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), a_save, lda, b, ldb, &
                  (1.0d0,0.0d0), r, m)

      ALLOCATE(w(n, nrhs))
      DO j = 1, nrhs
        DO i = 1, n
          w(i, j) = bdb(i, j)
        END DO
      END DO

      CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, w, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, r, w); RETURN
      END IF
      CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, w, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, r, w); RETURN
      END IF

      ALLOCATE(bbar(m, nrhs))
      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, w, n, &
                  (0.0d0,0.0d0), bbar, m)

      CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), bbar, m, b, ldb, &
                  (0.0d0,0.0d0), adb, lda)
      CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), r, m, w, n, &
                  (1.0d0,0.0d0), adb, lda)

      DO j = 1, nrhs
        DO i = 1, m
          bdb(i, j) = bbar(i, j)
        END DO
        DO i = m + 1, ldb
          bdb(i, j) = (0.0d0,0.0d0)
        END DO
      END DO

      DEALLOCATE(a_save, b_save, r, w, bbar)

    ELSE
      ! Case 4: TRANS='T', m<n — overdetermined LS of A^T
      ! W = (LL^T)^{-1} X_bar; V = A^T W; B_bar = V
      ! A_bar = -X V^T + W r^T  (where X = B(1:m,:))

      CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), a_save, lda, b, ldb, &
                  (1.0d0,0.0d0), r, n)

      ALLOCATE(w(m, nrhs))
      DO j = 1, nrhs
        DO i = 1, m
          w(i, j) = bdb(i, j)
        END DO
      END DO

      CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, w, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, r, w); RETURN
      END IF
      CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, w, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, r, w); RETURN
      END IF

      ALLOCATE(v(n, nrhs))
      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, w, m, &
                  (0.0d0,0.0d0), v, n)

      CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), b, ldb, v, n, &
                  (0.0d0,0.0d0), adb, lda)
      CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), w, m, r, n, &
                  (1.0d0,0.0d0), adb, lda)

      DO j = 1, nrhs
        DO i = 1, n
          bdb(i, j) = v(i, j)
        END DO
        DO i = n + 1, ldb
          bdb(i, j) = (0.0d0,0.0d0)
        END DO
      END DO

      DEALLOCATE(a_save, b_save, r, w, v)

    END IF

  ELSE

    IF (notran) THEN
      ! Case 2: TRANS='N', m<n — underdetermined min-norm
      ! Y = (LL^T)^{-1} B_save(1:m,:)
      ! U = (LL^T)^{-1} A X_bar
      ! V = A^T U
      ! B_bar = U; A_bar = -U X^T + Y (X_bar - V)^T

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

      ALLOCATE(xbar(n, nrhs))
      DO j = 1, nrhs
        DO i = 1, n
          xbar(i, j) = bdb(i, j)
        END DO
      END DO

      ALLOCATE(p(m, nrhs))
      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, xbar, n, &
                  (0.0d0,0.0d0), p, m)

      CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, p, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, xbar, p); RETURN
      END IF
      CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, p, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, xbar, p); RETURN
      END IF

      ALLOCATE(v(n, nrhs))
      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, p, m, &
                  (0.0d0,0.0d0), v, n)

      ALLOCATE(t(n, nrhs))
      DO j = 1, nrhs
        DO i = 1, n
          t(i, j) = xbar(i, j) - v(i, j)
        END DO
      END DO

      CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), p, m, b, ldb, &
                  (0.0d0,0.0d0), adb, lda)
      CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), y, m, t, n, &
                  (1.0d0,0.0d0), adb, lda)

      DO j = 1, nrhs
        DO i = 1, m
          bdb(i, j) = p(i, j)
        END DO
        DO i = m + 1, ldb
          bdb(i, j) = (0.0d0,0.0d0)
        END DO
      END DO

      DEALLOCATE(a_save, b_save, y, xbar, p, v, t)

    ELSE
      ! Case 3: TRANS='T', m>=n — underdetermined min-norm of A^T
      ! Y = (R^TR)^{-1} B_save(1:n,:)
      ! U = (R^TR)^{-1} A^T X_bar
      ! V = A U
      ! B_bar = U; A_bar = -X U^T + (X_bar - V) Y^T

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

      ALLOCATE(xbar(m, nrhs))
      DO j = 1, nrhs
        DO i = 1, m
          xbar(i, j) = bdb(i, j)
        END DO
      END DO

      ALLOCATE(p(n, nrhs))
      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, xbar, m, &
                  (0.0d0,0.0d0), p, n)

      CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, p, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, xbar, p); RETURN
      END IF
      CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, p, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, xbar, p); RETURN
      END IF

      ALLOCATE(v(m, nrhs))
      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, p, n, &
                  (0.0d0,0.0d0), v, m)

      ALLOCATE(t(m, nrhs))
      DO j = 1, nrhs
        DO i = 1, m
          t(i, j) = xbar(i, j) - v(i, j)
        END DO
      END DO

      CALL ZGEMM('N', 'T', m, n, nrhs, (-1.0d0,0.0d0), b, ldb, p, n, &
                  (0.0d0,0.0d0), adb, lda)
      CALL ZGEMM('N', 'T', m, n, nrhs, (1.0d0,0.0d0), t, m, y, n, &
                  (1.0d0,0.0d0), adb, lda)

      DO j = 1, nrhs
        DO i = 1, n
          bdb(i, j) = p(i, j)
        END DO
        DO i = n + 1, ldb
          bdb(i, j) = (0.0d0,0.0d0)
        END DO
      END DO

      DEALLOCATE(a_save, b_save, y, xbar, p, v, t)

    END IF

  END IF

END SUBROUTINE ZGELST_B
