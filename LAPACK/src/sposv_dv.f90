!  SPOSV_DV: Vector forward for SPOSV — one SPOSV; SGEMM + SPOTRS per direction.
!
!  =====================================================================
SUBROUTINE SPOSV_DV(uplo, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(IN) :: ad(ndir, lda, n)
  REAL, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  REAL :: ad_dir(lda, n), bd_dir(ldb, nrhs)

  EXTERNAL :: SPOSV, SPOTRS, SGEMM

  CALL SPOSV(uplo, n, nrhs, a, lda, b, ldb, info)
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    ad_dir(:, :) = ad(idir, :, :)
    DO j = 1, nrhs
      DO i = 1, n
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO
    CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad_dir, lda, b, ldb, 1.0e0, bd_dir, ldb)
    CALL SPOTRS(uplo, n, nrhs, a, lda, bd_dir, ldb, info_rs)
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

END SUBROUTINE SPOSV_DV
