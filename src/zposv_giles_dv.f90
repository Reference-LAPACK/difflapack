!  ZPOSV_DV: Vector forward for ZPOSV — one ZPOSV; ZGEMM + ZPOTRS per direction.
!
!  =====================================================================
SUBROUTINE ZPOSV_DV(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX*16, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: idir, info_rs, i, j
  COMPLEX*16 :: ad_dir(lda, n), bd_dir(ldb, nrhs)

  EXTERNAL :: ZPOSV, ZPOTRS, ZGEMM

  CALL ZPOSV(uplo, n, nrhs, a, lda, b, ldb, info)
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    ad_dir(:, :) = ad(idir, :, :)
    DO j = 1, nrhs
      DO i = 1, n
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO
    CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
    CALL ZPOTRS(uplo, n, nrhs, a, lda, bd_dir, ldb, info_rs)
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

END SUBROUTINE ZPOSV_DV
