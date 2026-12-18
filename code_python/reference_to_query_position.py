import re

_CIGAR_PATTERN = re.compile(r"(\d+)([MIDNSHP=X])")

def reference_to_query_position(reference_pos, cigar, alignment_start):
    """
    Map a 1-based reference position to its corresponding 1-based query position.
    
    Query positions include soft-clipped bases and exclude hard-clipped bases.
    
    Args:
        reference_pos: 1-based position in the reference sequence.
        cigar: Alignment CIGAR string.
        alignment_start: 1-based reference position where the alignment starts.
        
    Returns:
        The corresponding 1-based position in the query sequence, or:
        -1: reference_pos is before the alignment.
        -2: reference_pos is after the aligned reference span.
        -3: reference_pos falls within a deletion or skipped reference region.
        
    Example:
        The alignment starts at reference position 5 and has CIGAR
        "3M1I3M1D5M":

        Reference positions:  1  2  3  4  5  6  7  -  8  9 10 11 12 13 14 15 16
        Reference sequence:   C  C  A  T  A  C  T  -  G  A  A  C  T  G  A  C  T
        Query sequence:                   A  C  T  A  G  A  A  -  T  G  G  C  T
                                                   ↑           ↑
                                               insertion    deletion

        reference_to_query_position(6, "3M1I3M1D5M", 5) returns 2.
    """
    operations = _CIGAR_PATTERN.findall(cigar)
    if (
        not operations
        or "".join(f"{length}{operation}" for length, operation in operations) != cigar
        or any(int(length) <= 0 for length, _ in operations)
    ):
        raise ValueError(f"Invalid or unsupported CIGAR string: {cigar!r}")

    if reference_pos < alignment_start:
        return -1

    current_reference_pos = alignment_start
    current_query_pos = 1

    for length_text, operation in operations:
        length = int(length_text)

        if operation in "M=X":
            if current_reference_pos <= reference_pos < current_reference_pos + length:
                return current_query_pos + (reference_pos - current_reference_pos)
            current_reference_pos += length
            current_query_pos += length

        elif operation in "DN":
            if current_reference_pos <= reference_pos < current_reference_pos + length:
                return -3
            current_reference_pos += length

        elif operation in "IS":
            current_query_pos += length

        # H and P consume neither reference nor query positions.

    return -2
