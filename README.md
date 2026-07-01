helixkit
========

Nucleotide toolkit: complement, six-frame translation, ORF finding, FASTA.

Usage::

    import helixkit
    print(helixkit.translate('ATGGCCGGGTAA'), len(helixkit.find_orfs('ATGAAATAA'*2)))
