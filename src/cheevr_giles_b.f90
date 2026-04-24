! CHEEVR_B: Reverse-mode adjoint for CHEEVR (full spectrum m = n only).
SUBROUTINE CHEEVR_B(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, isuppz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, lrwork, liwork, il, iu
  INTEGER, INTENT(OUT) :: m, info
  REAL, INTENT(IN) :: abstol, vl, vu
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(lda, *)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  INTEGER, INTENT(OUT) :: isuppz(*)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHEEVR, CHEMM_EIG_GILES_REVERSE_CORE, LSAME
  COMPLEX, ALLOCATABLE :: ALOCAL(:, :)
  INTEGER :: i, j, info_core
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
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL CHEEVR(jobz, range, uplo, n, ALOCAL, N, vl, vu, il, iu, abstol, m, w, z, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -2
    DEALLOCATE(ALOCAL)
    RETURN
  END IF
  CALL CHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, info_core)
  DEALLOCATE(ALOCAL)
END SUBROUTINE CHEEVR_B
