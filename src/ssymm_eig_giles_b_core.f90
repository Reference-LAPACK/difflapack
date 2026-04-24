! Shared core: Giles reverse for real symmetric eigendecomposition (single precision).

SUBROUTINE SSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda
  CHARACTER, INTENT(IN) :: uplo
  REAL, INTENT(IN) :: w(*), wd(*)
  REAL, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  REAL, INTENT(OUT) :: ad(lda, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: SGEMM, LSAME

  REAL, ALLOCATABLE :: Fmat(:, :), VtZd(:, :), S(:, :)
  REAL, ALLOCATABLE :: temp(:, :), Abar_full(:, :)
  REAL :: eps_scale, denom
  INTEGER :: i, j, m

  info = 0
  m = n
  IF (n < 1) RETURN

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = 0.0E0
    END DO
  END DO

  ALLOCATE(Fmat(m, m), VtZd(m, m), S(m, m))
  ALLOCATE(temp(n, m), Abar_full(n, n))

  eps_scale = 10.0E0 * EPSILON(1.0E0)

  CALL SGEMM('T', 'N', m, m, n, 1.0E0, z, ldz, zd, ldz, 0.0E0, VtZd, m)

  S = 0.0E0
  DO i = 1, m
    DO j = 1, m
      denom = w(j) - w(i)
      IF (i /= j) THEN
        IF (ABS(denom) > eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) THEN
          Fmat(i, j) = 1.0E0 / denom
        ELSE
          Fmat(i, j) = 0.0E0
        END IF
        S(i, j) = Fmat(i, j) * VtZd(i, j)
      END IF
    END DO
    S(i, i) = S(i, i) + wd(i)
  END DO

  CALL SGEMM('N', 'N', n, m, m, 1.0E0, z, ldz, S, m, 0.0E0, temp, n)
  CALL SGEMM('N', 'T', n, n, m, 1.0E0, temp, n, z, ldz, 0.0E0, Abar_full, n)

  DO j = 1, n
    DO i = j+1, n
      Abar_full(i, j) = 0.5E0 * (Abar_full(i, j) + Abar_full(j, i))
      Abar_full(j, i) = Abar_full(i, j)
    END DO
  END DO

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * Abar_full(i, j)
        ELSE
          ad(i, j) = Abar_full(i, j)
        END IF
      END DO
      DO i = 1, j-1
        ad(i, j) = 0.0E0
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, j
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * Abar_full(i, j)
        ELSE
          ad(i, j) = Abar_full(i, j)
        END IF
      END DO
      DO i = j+1, n
        ad(i, j) = 0.0E0
      END DO
    END DO
  END IF

  DEALLOCATE(Fmat, VtZd, S, temp, Abar_full)
END SUBROUTINE SSYMM_EIG_GILES_REVERSE_CORE
