!  ZGETRI_DV: Vector forward mode for ZGETRI (multiple dA directions).
!
!  Primal (LAPACK): ZGETRI assumes A already holds ZGETRF factors and IPIV is supplied.
!  This wrapper follows that contract (no internal ZGETRF call).
!
!  For each idir, d(inv) = -inv * dA_idir * inv.
!
!  AD, DASAVE, WTMP carry a third dimension NDIR.
!  Workspace: LWORK >= MAX(1,N), or LWORK = -1 for query (WORK(1) optimal; no inverse/tangents).
!  =====================================================================
SUBROUTINE ZGETRI_DV(N, A, AD, LDA, IPIV, WORK, LWORK, INFO, NDIR)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: N, LDA, LWORK, NDIR
  INTEGER, INTENT(OUT) :: INFO
  INTEGER, INTENT(IN) :: IPIV(*)
  COMPLEX*16, INTENT(INOUT) :: A(LDA, *)
  COMPLEX*16, INTENT(INOUT) :: AD(NDIR, LDA, N)
  COMPLEX*16, INTENT(INOUT) :: WORK(*)
  COMPLEX*16, ALLOCATABLE :: DASAVE(:, :), WTMP(:, :)

  INTEGER :: IDIR, I, J
  COMPLEX*16, PARAMETER :: ONE = (1.0d0, 0.0d0), MONE = (-1.0d0, 0.0d0), ZERO = (0.0d0, 0.0d0)

  EXTERNAL :: ZGETRI, ZGEMM

  INFO = 0
  IF (N < 0 .OR. NDIR < 1) THEN
    INFO = -1
    RETURN
  END IF
  IF (N == 0) THEN
    RETURN
  END IF
  IF (LWORK /= -1 .AND. LWORK < MAX(1, N)) THEN
    INFO = -7
    RETURN
  END IF

  ALLOCATE(DASAVE(LDA, N), WTMP(LDA, N))

  CALL ZGETRI(N, A, LDA, IPIV, WORK, LWORK, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(DASAVE, WTMP)
    RETURN
  END IF
  IF (LWORK == -1) THEN
    DEALLOCATE(DASAVE, WTMP)
    RETURN
  END IF

  DO IDIR = 1, NDIR
    DO J = 1, N
      DO I = 1, N
        DASAVE(I, J) = ad(IDIR, I, J)
      END DO
    END DO
    CALL ZGEMM('N', 'N', N, N, N, MONE, A, LDA, DASAVE, LDA, ZERO, WTMP, LDA)
    CALL ZGEMM('N', 'N', N, N, N, ONE, WTMP, LDA, A, LDA, ZERO, DASAVE, LDA)
    DO J = 1, N
      DO I = 1, N
        ad(IDIR, I, J) = DASAVE(I, J)
      END DO
    END DO
  END DO

  DEALLOCATE(DASAVE, WTMP)

END SUBROUTINE ZGETRI_DV
