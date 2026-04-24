!  CGETRS_DV: Vector forward for CGETRS (TRANS='N', 'T', or 'C'), fixed pivots.
!
!  =====================================================================
SUBROUTINE CGETRS_DV(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: idir, info_rs, i, j
  COMPLEX :: ad_dir(lda, n), bd_dir(ldb, nrhs)

  EXTERNAL :: CGETRS, CGEMM

  info = 0
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't' &
       .OR. trans == 'C' .OR. trans == 'c')) THEN
    info = -1
    RETURN
  END IF

  DO idir = 1, ndir
    ad_dir(:, :) = ad(idir, :, :)
    DO j = 1, nrhs
      DO i = 1, n
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO
    IF (trans == 'N' .OR. trans == 'n') THEN
      CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
      CALL CGETRS('N', n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
    ELSE IF (trans == 'T' .OR. trans == 't') THEN
      CALL CGEMM('T', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
      CALL CGETRS('T', n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
    ELSE
      CALL CGEMM('C', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
      CALL CGETRS('C', n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
    END IF
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = bd_dir(i, j)
      END DO
    END DO
  END DO

END SUBROUTINE CGETRS_DV
