!  SGTSV_DV: Vector forward — one SGTTRF + SGTTRS for X, then SGTTRS per tangent direction.
!
!  DU2 and IPIV are outputs of SGTTRF (same as SGTSV_D).
!
!  =====================================================================
SUBROUTINE SGTSV_DV(n, nrhs, dl, dldl, d, dd, du, dudu, du2, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: n, nrhs, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(n)
  REAL, INTENT(INOUT) :: dl(*), d(*), du(*), b(ldb, *)
  REAL, INTENT(OUT) :: du2(max(1, n - 2))
  REAL, INTENT(IN) :: dldl(max(1, n - 1), ndir), dd(ndir, n), dudu(max(1, n - 1), ndir)
  ! Tapenade-style vector layout: leading dimension is direction.
  REAL, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: i, ir, idir, info_rs
  REAL :: btmp(ldb, nrhs)

  EXTERNAL :: SGTTRF, SGTTRS

  CALL SGTTRF(n, dl, d, du, du2, ipiv, info)
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL SGTTRS('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
    RETURN
  END IF

  DO idir = 1, ndir
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = bd(idir, i, ir)
      END DO
    END DO
    DO ir = 1, nrhs
      DO i = 1, n
        btmp(i, ir) = btmp(i, ir) - dd(idir, i)*b(i, ir)
        IF (n > 1) THEN
          IF (i > 1) btmp(i, ir) = btmp(i, ir) - dldl(idir, i - 1)*b(i - 1, ir)
          IF (i < n) btmp(i, ir) = btmp(i, ir) - dudu(idir, i)*b(i + 1, ir)
        END IF
      END DO
    END DO
    CALL SGTTRS('N', n, nrhs, dl, d, du, du2, ipiv, btmp, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO ir = 1, nrhs
      DO i = 1, n
        bd(idir, i, ir) = btmp(i, ir)
      END DO
    END DO
  END DO

END SUBROUTINE SGTSV_DV
