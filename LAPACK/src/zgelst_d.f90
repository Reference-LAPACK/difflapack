!  ZGELST_D: Forward-mode tangent for DGELS (least squares via QR/LQ).
!
!  Handles all 4 cases:
!    TRANS='N', m>=n: overdetermined LS  (QR factorization)
!    TRANS='N', m<n:  underdetermined min-norm (LQ factorization)
!    TRANS='T', m>=n: underdetermined min-norm of A^T (QR factorization)
!    TRANS='T', m<n:  overdetermined LS of A^T (LQ factorization)
!
!  Overdetermined: differentiating M^T M X = M^T B gives
!    dX = (M^T M)^{-1} [M^T(dB - dM X) + dM^T r]
!
!  Underdetermined: differentiating X = M^T(MM^T)^{-1}B gives
!    dX = M^T(MM^T)^{-1}(dB - dM X - M dM^T Y) + dM^T Y
!  where Y = (MM^T)^{-1} B_orig.
!
!  =====================================================================
SUBROUTINE ZGELST_D(trans, m, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: m, n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  DOUBLE COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE COMPLEX, INTENT(IN) :: ad(lda, *)
  DOUBLE COMPLEX, INTENT(INOUT) :: bd(ldb, *)

  LOGICAL :: notran, overdetermined
  INTEGER :: lwk, info_q, info_t, i, j, sol_dim, rhs_dim, mn
  DOUBLE COMPLEX :: wq(1)
  DOUBLE COMPLEX, ALLOCATABLE :: work(:), a_save(:,:), b_save(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: r(:,:), rhs_arr(:,:)
  DOUBLE COMPLEX, ALLOCATABLE :: y(:,:), z(:,:), f(:,:)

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
      ! M=A, r = B-AX, dX = (R^TR)^{-1}[A^T(dB-dA X) + dA^T r]

      CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), a_save, lda, b, ldb, &
                  (1.0d0,0.0d0), r, m)

      CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), ad, lda, b, ldb, &
                  (1.0d0,0.0d0), bd, ldb)

      ALLOCATE(rhs_arr(n, nrhs))
      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, bd, ldb, &
                  (0.0d0,0.0d0), rhs_arr, n)
      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), ad, lda, r, m, &
                  (1.0d0,0.0d0), rhs_arr, n)

      DEALLOCATE(a_save, b_save, r)

      CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, rhs_arr, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(rhs_arr); RETURN
      END IF
      CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, rhs_arr, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(rhs_arr); RETURN
      END IF

      DO j = 1, nrhs
        DO i = 1, n
          bd(i, j) = rhs_arr(i, j)
        END DO
        DO i = n + 1, ldb
          bd(i, j) = (0.0d0,0.0d0)
        END DO
      END DO
      DEALLOCATE(rhs_arr)

    ELSE
      ! Case 4: TRANS='T', m<n — overdetermined LS of A^T
      ! M=A^T, r = B-A^T X, dX = (LL^T)^{-1}[A(dB-dA^T X) + dA r]

      CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), a_save, lda, b, ldb, &
                  (1.0d0,0.0d0), r, n)

      ALLOCATE(f(n, nrhs))
      DO j = 1, nrhs
        DO i = 1, n
          f(i, j) = bd(i, j)
        END DO
      END DO
      CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), ad, lda, b, ldb, &
                  (1.0d0,0.0d0), f, n)

      ALLOCATE(rhs_arr(m, nrhs))
      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, f, n, &
                  (0.0d0,0.0d0), rhs_arr, m)
      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), ad, lda, r, n, &
                  (1.0d0,0.0d0), rhs_arr, m)

      DEALLOCATE(a_save, b_save, r, f)

      CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, rhs_arr, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(rhs_arr); RETURN
      END IF
      CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, rhs_arr, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(rhs_arr); RETURN
      END IF

      DO j = 1, nrhs
        DO i = 1, m
          bd(i, j) = rhs_arr(i, j)
        END DO
        DO i = m + 1, ldb
          bd(i, j) = (0.0d0,0.0d0)
        END DO
      END DO
      DEALLOCATE(rhs_arr)

    END IF

  ELSE

    IF (notran) THEN
      ! Case 2: TRANS='N', m<n — underdetermined min-norm
      ! M=A, factor=LL^T (L lower, m×m)
      ! Y = (LL^T)^{-1} B_save(1:m,:)
      ! dX = A^T(LL^T)^{-1}(dB - dA X - A dA^T Y) + dA^T Y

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

      ALLOCATE(z(n, nrhs))
      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), ad, lda, y, m, &
                  (0.0d0,0.0d0), z, n)

      ALLOCATE(f(m, nrhs))
      DO j = 1, nrhs
        DO i = 1, m
          f(i, j) = bd(i, j)
        END DO
      END DO
      CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), ad, lda, b, ldb, &
                  (1.0d0,0.0d0), f, m)
      CALL ZGEMM('N', 'N', m, nrhs, n, (-1.0d0,0.0d0), a_save, lda, z, n, &
                  (1.0d0,0.0d0), f, m)

      CALL ZTRTRS('L', 'N', 'N', m, nrhs, a, lda, f, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, z, f); RETURN
      END IF
      CALL ZTRTRS('L', 'C', 'N', m, nrhs, a, lda, f, m, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, z, f); RETURN
      END IF

      CALL ZGEMM('C', 'N', n, nrhs, m, (1.0d0,0.0d0), a_save, lda, f, m, &
                  (1.0d0,0.0d0), z, n)

      DO j = 1, nrhs
        DO i = 1, n
          bd(i, j) = z(i, j)
        END DO
        DO i = n + 1, ldb
          bd(i, j) = (0.0d0,0.0d0)
        END DO
      END DO

      DEALLOCATE(a_save, b_save, y, z, f)

    ELSE
      ! Case 3: TRANS='T', m>=n — underdetermined min-norm of A^T
      ! M=A^T, factor=R^TR (R upper, n×n)
      ! Y = (R^TR)^{-1} B_save(1:n,:)
      ! dX = A(R^TR)^{-1}(dB - dA^T X - A^T dA Y) + dA Y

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

      ALLOCATE(z(m, nrhs))
      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), ad, lda, y, n, &
                  (0.0d0,0.0d0), z, m)

      ALLOCATE(f(n, nrhs))
      DO j = 1, nrhs
        DO i = 1, n
          f(i, j) = bd(i, j)
        END DO
      END DO
      CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), ad, lda, b, ldb, &
                  (1.0d0,0.0d0), f, n)
      CALL ZGEMM('C', 'N', n, nrhs, m, (-1.0d0,0.0d0), a_save, lda, z, m, &
                  (1.0d0,0.0d0), f, n)

      CALL ZTRTRS('U', 'C', 'N', n, nrhs, a, lda, f, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, z, f); RETURN
      END IF
      CALL ZTRTRS('U', 'N', 'N', n, nrhs, a, lda, f, n, info_t)
      IF (info_t /= 0) THEN
        info = info_t; DEALLOCATE(a_save, b_save, y, z, f); RETURN
      END IF

      CALL ZGEMM('N', 'N', m, nrhs, n, (1.0d0,0.0d0), a_save, lda, f, n, &
                  (1.0d0,0.0d0), z, m)

      DO j = 1, nrhs
        DO i = 1, m
          bd(i, j) = z(i, j)
        END DO
        DO i = m + 1, ldb
          bd(i, j) = (0.0d0,0.0d0)
        END DO
      END DO

      DEALLOCATE(a_save, b_save, y, z, f)

    END IF

  END IF

END SUBROUTINE ZGELST_D
