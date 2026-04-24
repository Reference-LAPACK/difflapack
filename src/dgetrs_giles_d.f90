!  DGETRS_D: Forward tangent for DGETRS with fixed pivots (TRANS='N' or 'T').
!
!  Primal: DGETRF then DGETRS(TRANS,...).  B holds X.  Tangents dA (packed LU), dB.
!  TRANS='N': dX = A^{-1}(dB - dA X).
!  TRANS='T': dX = A^{-T}(dB - dA^T X).
!
!  Unsupported TRANS -> INFO = -1.
!
!  =====================================================================
SUBROUTINE DGETRS_D(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: b(ldb, *)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: info_rs

  EXTERNAL :: DGETRS, DGEMM

  info = 0
  IF (trans == 'N' .OR. trans == 'n') THEN
    CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad, lda, b, ldb, 1.0d0, bd, ldb)
    CALL DGETRS('N', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE IF (trans == 'T' .OR. trans == 't') THEN
    CALL DGEMM('T', 'N', n, nrhs, n, -1.0d0, ad, lda, b, ldb, 1.0d0, bd, ldb)
    CALL DGETRS('T', n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  ELSE
    info = -1
    RETURN
  END IF

  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE DGETRS_D
