!  DTRTRS_DV: Vector forward for DTRTRS (DIAG='N' or 'U'; TRANS='N' or 'T').
!
!  =====================================================================
SUBROUTINE DTRTRS_DV(uplo, trans, diag, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, info_rs, i, j
  DOUBLE PRECISION :: ad_dir(lda, n), bd_dir(ldb, nrhs)
  DOUBLE PRECISION :: adw(n, n)

  EXTERNAL :: DTRTRS, DGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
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
      IF (diag == 'U' .OR. diag == 'u') THEN
        adw(:, :) = ad_dir(1:n, 1:n)
        DO i = 1, n
          adw(i, i) = 0.0d0
        END DO
        CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, adw, n, b, ldb, 1.0d0, bd_dir, ldb)
      ELSE
        CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad_dir, lda, b, ldb, 1.0d0, bd_dir, ldb)
      END IF
      CALL DTRTRS(uplo, 'N', diag, n, nrhs, a, lda, bd_dir, ldb, info_rs)
    ELSE
      IF (diag == 'U' .OR. diag == 'u') THEN
        adw(:, :) = ad_dir(1:n, 1:n)
        DO i = 1, n
          adw(i, i) = 0.0d0
        END DO
        CALL DGEMM('T', 'N', n, nrhs, n, -1.0d0, adw, n, b, ldb, 1.0d0, bd_dir, ldb)
      ELSE
        CALL DGEMM('T', 'N', n, nrhs, n, -1.0d0, ad_dir, lda, b, ldb, 1.0d0, bd_dir, ldb)
      END IF
      CALL DTRTRS(uplo, 'T', diag, n, nrhs, a, lda, bd_dir, ldb, info_rs)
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

END SUBROUTINE DTRTRS_DV
