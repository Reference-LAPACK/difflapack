!  STRTRS_D: Forward tangent for STRTRS (DIAG='N' or 'U'; TRANS='N' or 'T').
!
!  Primal solved op(A) X = B; B holds X.  Fixed triangular structure in A.
!
!  Unsupported DIAG or TRANS -> INFO = -2 or -1.
!
!  =====================================================================
SUBROUTINE STRTRS_D(uplo, trans, diag, n, nrhs, a, ad, lda, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *), ad(lda, *), b(ldb, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs
  REAL, ALLOCATABLE :: adw(:, :)
  INTEGER :: i

  EXTERNAL :: STRTRS, SGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF

  IF (trans == 'N' .OR. trans == 'n') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = 0.0e0
      END DO
      CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, adw, n, b, ldb, 1.0e0, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
    END IF
    CALL STRTRS(uplo, 'N', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    IF (diag == 'U' .OR. diag == 'u') THEN
      ALLOCATE(adw(n, n))
      adw(1:n, 1:n) = ad(1:n, 1:n)
      DO i = 1, n
        adw(i, i) = 0.0e0
      END DO
      CALL SGEMM('T', 'N', n, nrhs, n, -1.0e0, adw, n, b, ldb, 1.0e0, bd, ldb)
      DEALLOCATE(adw)
    ELSE
      CALL SGEMM('T', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
    END IF
    CALL STRTRS(uplo, 'T', diag, n, nrhs, a, lda, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE STRTRS_D
