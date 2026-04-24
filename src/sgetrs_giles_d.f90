!  SGETRS_D: Forward tangent for SGETRS with fixed pivots (TRANS='N' or 'T').
!
!  =====================================================================
SUBROUTINE SGETRS_D(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(IN) :: b(ldb, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: SGETRS, SGEMM

  info = 0
  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
    CALL SGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    CALL SGEMM('T', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
    CALL SGETRS('T', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SGETRS_D
