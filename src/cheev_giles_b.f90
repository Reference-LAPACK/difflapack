! CHEEV_B: Reverse-mode adjoint for CHEEV.
SUBROUTINE CHEEV_B(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(lda, *)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHEEV, CHEMM_EIG_GILES_REVERSE_CORE, LSAME, CLACPY
  COMPLEX, ALLOCATABLE :: ALOCAL(:, :)
  INTEGER :: i, j, info_core
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  ALLOCATE(ALOCAL(N, N))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, N
      DO i = 1, N
        IF (i >= j) THEN
          ALOCAL(i, j) = a(i, j)
        ELSE
          ALOCAL(i, j) = CONJG(a(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = 1, N
        IF (i <= j) THEN
          ALOCAL(i, j) = a(i, j)
        ELSE
          ALOCAL(i, j) = CONJG(a(j, i))
        END IF
      END DO
    END DO
  END IF
  CALL CHEEV(jobz, uplo, n, ALOCAL, N, w, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL CLACPY('A', n, n, ALOCAL, n, z, ldz)
  CALL CHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info_core)
  DEALLOCATE(ALOCAL)
END SUBROUTINE CHEEV_B
