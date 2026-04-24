!  ZTRTRS_DV: Vector forward for ZTRTRS (DIAG='N' or 'U'; TRANS='N', 'T', or 'C').
!
!  =====================================================================
SUBROUTINE ZTRTRS_DV(uplo, trans, diag, n, nrhs, a, ad, lda, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: uplo, trans, diag
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(IN) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX*16, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: idir, info_rs, i, j
  COMPLEX*16 :: ad_dir(lda, n), bd_dir(ldb, nrhs)
  COMPLEX*16 :: adw(n, n)
  CHARACTER :: trs

  EXTERNAL :: ZTRTRS, ZGEMM

  info = 0
  IF (.NOT. (diag == 'N' .OR. diag == 'n' .OR. diag == 'U' .OR. diag == 'u')) THEN
    info = -2
    RETURN
  END IF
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
      trs = 'N'
      IF (diag == 'U' .OR. diag == 'u') THEN
        adw(:, :) = ad_dir(1:n, 1:n)
        DO i = 1, n
          adw(i, i) = (0.0d0, 0.0d0)
        END DO
        CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd_dir, ldb)
      ELSE
        CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
      END IF
    ELSE IF (trans == 'T' .OR. trans == 't') THEN
      trs = 'T'
      IF (diag == 'U' .OR. diag == 'u') THEN
        adw(:, :) = ad_dir(1:n, 1:n)
        DO i = 1, n
          adw(i, i) = (0.0d0, 0.0d0)
        END DO
        CALL ZGEMM('T', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd_dir, ldb)
      ELSE
        CALL ZGEMM('T', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
      END IF
    ELSE
      trs = 'C'
      IF (diag == 'U' .OR. diag == 'u') THEN
        adw(:, :) = ad_dir(1:n, 1:n)
        DO i = 1, n
          adw(i, i) = (0.0d0, 0.0d0)
        END DO
        CALL ZGEMM('C', 'N', n, nrhs, n, neg_one, adw, n, b, ldb, one, bd_dir, ldb)
      ELSE
        CALL ZGEMM('C', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
      END IF
    END IF
    CALL ZTRTRS(uplo, trs, diag, n, nrhs, a, lda, bd_dir, ldb, info_rs)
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

END SUBROUTINE ZTRTRS_DV
