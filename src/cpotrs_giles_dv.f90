!  CPOTRS_DV: Vector forward for CPOTRS (HPD Cholesky factors).
!
!  =====================================================================
SUBROUTINE CPOTRS_DV(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: idir, info_rs, i, j
  COMPLEX :: ad_dir(lda, n), bd_dir(ldb, nrhs)

  EXTERNAL :: CPOTRS, CGEMM

  info = 0

  DO idir = 1, ndir
    ad_dir(:, :) = ad(idir, :, :)
    DO j = 1, nrhs
      DO i = 1, n
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO
    CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
    CALL CPOTRS(uplo, n, nrhs, a, lda, bd_dir, ldb, info_rs)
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

END SUBROUTINE CPOTRS_DV
