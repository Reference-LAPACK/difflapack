!  CGESV_DV: Vector forward for CGESV — one CGESV; CGEMM + CGETRS per direction.
!
!  =====================================================================
SUBROUTINE CGESV_DV(n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX, PARAMETER :: neg_one = (-1.0e0, 0.0e0), one = (1.0e0, 0.0e0)
  INTEGER :: idir, info_rs, i, j
  COMPLEX :: ad_dir(lda, n), bd_dir(ldb, nrhs)

  EXTERNAL :: CGESV, CGETRS, CGEMM

  CALL CGESV(n, nrhs, a, lda, ipiv, b, ldb, info)
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    ad_dir(:, :) = ad(idir, :, :)
    DO j = 1, nrhs
      DO i = 1, n
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO
    CALL CGEMM('N', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
    CALL CGETRS('N', n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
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

END SUBROUTINE CGESV_DV
