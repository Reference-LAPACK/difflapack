! Giles reverse for Hermitian eigendecomposition (COMPLEX*16), full spectrum m = n.
! A = Z diag(w) Z^H, w real, Z unitary columns.

SUBROUTINE ZHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: n, ldz, lda
  CHARACTER, INTENT(IN) :: uplo
  DOUBLE PRECISION, INTENT(IN) :: w(*), wd(*)
  COMPLEX*16, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16, INTENT(OUT) :: ad(lda, *)
  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: ZGEMM, LSAME

  COMPLEX*16, ALLOCATABLE :: VhZd(:, :), S(:, :)
  COMPLEX*16, ALLOCATABLE :: temp(:, :), G(:, :), Abar(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: Freal(:, :)
  DOUBLE PRECISION :: eps_scale, denom
  INTEGER :: i, j, m
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0), CONE = (1.0D0, 0.0D0)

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

  eps_scale = 10.0D0 * EPSILON(1.0D0)

  CALL ZGEMM('C', 'N', m, m, n, CONE, z, ldz, zd, ldz, CZERO, VhZd, m)

  S = CZERO
  DO i = 1, m
    DO j = 1, m
      denom = w(j) - w(i)
      IF (i /= j) THEN
        IF (ABS(denom) > eps_scale * MAX(ABS(w(i)), ABS(w(j)), 1.0D0)) THEN
          Freal(i, j) = 1.0D0 / denom
        ELSE
          Freal(i, j) = 0.0D0
        END IF
        S(i, j) = DCMPLX(Freal(i, j), 0.0D0) * VhZd(i, j)
      END IF
    END DO
    S(i, i) = S(i, i) + DCMPLX(wd(i), 0.0D0)
  END DO

  CALL ZGEMM('N', 'N', n, m, m, CONE, z, ldz, S, m, CZERO, temp, n)
  CALL ZGEMM('N', 'C', n, n, m, CONE, temp, n, z, ldz, CZERO, G, n)

  DO j = 1, n
    DO i = 1, n
      Abar(i, j) = 0.5D0 * (G(i, j) + DCONJG(G(j, i)))
    END DO
  END DO

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, n
        IF (i /= j) THEN
          ad(i, j) = 2.0D0 * Abar(i, j)
        ELSE
          ad(i, j) = DCMPLX(DBLE(Abar(i, j)), 0.0D0)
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
          ad(i, j) = 2.0D0 * Abar(i, j)
        ELSE
          ad(i, j) = DCMPLX(DBLE(Abar(i, j)), 0.0D0)
        END IF
      END DO
      DO i = j+1, n
        ad(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(Freal, VhZd, S, temp, G, Abar)
END SUBROUTINE ZHEMM_EIG_GILES_REVERSE_CORE
