!  SPTEQR_D: Forward-mode differentiated SPTEQR (single precision, positive definite tridiagonal QR)
!
!  Banded dA (LDAB x N) + SGBMV / SGEMM + SHADAMARD — same structure as DPTEQR_D.
!
SUBROUTINE SPTEQR_D(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, n
  INTEGER, INTENT(OUT) :: info

  REAL, INTENT(INOUT) :: d(*), e(*), z(ldz, *), zd(ldz, *)
  REAL, INTENT(INOUT) :: dd(*), ed(*)
  REAL :: work(*), workd(*)

  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

  INTEGER :: i, j

  REAL, DIMENSION(:, :), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

  EXTERNAL :: SPTEQR, SGEMM, SGBMV, SHADAMARD

  CALL SPTEQR(COMPZ, N, D, E, Z, LDZ, WORK, INFO)
  IF (INFO /= 0) RETURN

  ALLOCATE(AB(LDAB, N))
  AB = ZERO
  DO j = 1, N
    AB(2, j) = DD(j)
  END DO
  DO j = 2, N
    AB(1, j) = ED(j-1)
  END DO
  DO j = 1, N-1
    AB(3, j) = ED(j)
  END DO

  ALLOCATE(Temp(N, N))
  DO j = 1, N
    CALL SGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1, j), 1, ZERO, Temp(1, j), 1)
  END DO

  ALLOCATE(VtTdV(N, N))
  CALL SGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

  DO i = 1, N
    DD(i) = VtTdV(i, i)
  END DO

  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) Fmat(i, j) = ONE / (D(j) - D(i))
    END DO
  END DO

  ALLOCATE(FVtTdV(N, N))
  CALL SHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
  CALL SGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, ZD, LDZ)

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV)

END SUBROUTINE SPTEQR_D
