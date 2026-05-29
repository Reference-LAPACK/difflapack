!  DGETRS_DV: Vector forward for DGETRS (TRANS='N' or 'T'), fixed pivots.
!
!  =====================================================================
SUBROUTINE DGETRS_DV(trans, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: trans
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: ipiv(*)
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  DOUBLE PRECISION :: ad_dir(lda, n), bd_dir(ldb, nrhs)

  EXTERNAL :: DGETRS, DGEMM

  info = 0
  IF (.NOT. (trans == 'N' .OR. trans == 'n' .OR. trans == 'T' .OR. trans == 't')) THEN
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
      CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad_dir, lda, b, ldb, 1.0d0, bd_dir, ldb)
      CALL DGETRS('N', n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
    ELSE
      CALL DGEMM('T', 'N', n, nrhs, n, -1.0d0, ad_dir, lda, b, ldb, 1.0d0, bd_dir, ldb)
      CALL DGETRS('T', n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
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

END SUBROUTINE DGETRS_DV
