! Giles reverse for Hermitian eigendecomposition (default COMPLEX kind), full spectrum.

SUBROUTINE CHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda
  CHARACTER, INTENT(IN) :: uplo
  REAL, INTENT(IN) :: w(*), wd(*)
  COMPLEX, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  COMPLEX, INTENT(OUT) :: ad(lda, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: CGEMM, LSAME

  COMPLEX, ALLOCATABLE :: VhZd(:, :), S(:, :)
  COMPLEX, ALLOCATABLE :: temp(:, :), G(:, :), Abar(:, :)
  REAL, ALLOCATABLE :: Freal(:, :)
  REAL :: eps_scale, denom
  INTEGER :: i, j, m
  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0), CONE = (1.0E0, 0.0E0)

  info = 0
  m = n
  IF (n < 1) RETURN

  DO j = 1, n
    DO i = 1, n
      ad(i, j) = CZERO
    END DO
  END DO

  ALLOCATE(Freal(m, m), VhZd(m, m), S(m, m))
  ALLOCATE(temp(n, m), G(n, n), Abar(n, n))

  eps_scale = 10.0E0 * EPSILON(1.0E0)

  CALL CGEMM('C', 'N', m, m, n, CONE, z, ldz, zd, ldz, CZERO, VhZd, m)

  S = CZERO
  DO i = 1, m
    DO j = 1, m
      denom = w(j) - w(i)
      IF (i /= j) THEN
        IF (ABS(denom) > eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) THEN
          Freal(i, j) = 1.0E0 / denom
        ELSE
          Freal(i, j) = 0.0E0
        END IF
        S(i, j) = CMPLX(Freal(i, j), 0.0E0) * VhZd(i, j)
      END IF
    END DO
    S(i, i) = S(i, i) + CMPLX(wd(i), 0.0E0)
  END DO

  CALL CGEMM('N', 'N', n, m, m, CONE, z, ldz, S, m, CZERO, temp, n)
  CALL CGEMM('N', 'C', n, n, m, CONE, temp, n, z, ldz, CZERO, G, n)

  DO j = 1, n
    DO i = 1, n
      Abar(i, j) = 0.5E0 * (G(i, j) + CONJG(G(j, i)))
    END DO
  END DO

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * Abar(i, j)
        ELSE
          ad(i, j) = CMPLX(REAL(Abar(i, j)), 0.0E0)
        END IF
      END DO
      DO i = 1, j-1
        ad(i, j) = CZERO
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, j
        IF (i /= j) THEN
          ad(i, j) = 2.0E0 * Abar(i, j)
        ELSE
          ad(i, j) = CMPLX(REAL(Abar(i, j)), 0.0E0)
        END IF
      END DO
      DO i = j+1, n
        ad(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(Freal, VhZd, S, temp, G, Abar)
END SUBROUTINE CHEMM_EIG_GILES_REVERSE_CORE
