"""Tests for Gene class"""
import pickle
import sqlite3
import pytest
from unittest.mock import patch
from seqmat import Gene


class TestGene:
    """Test cases for Gene functionality"""
    
    def test_gene_initialization(self):
        """Test Gene object creation"""
        gene = Gene(
            gene_name="KRAS",
            gene_id="ENSG00000133703", 
            rev=False,
            chrm="12",
            transcripts={"ENST00000311936": {"transcript_id": "ENST00000311936"}},
            organism="hg38"
        )
        
        assert gene.gene_name == "KRAS"
        assert gene.gene_id == "ENSG00000133703"
        assert gene.chrm == "12"
        assert len(gene) == 1
    
    def test_gene_string_representations(self):
        """Test __str__ and __repr__ methods"""
        gene = Gene("KRAS", "ENSG00000133703", False, "12", {})
        
        assert "KRAS" in str(gene)
        assert "ENSG00000133703" in str(gene)
        assert repr(gene) == "Gene(KRAS)"
    
    def test_gene_iteration(self):
        """Test iterating over transcripts"""
        transcripts = {
            "ENST1": {
                "transcript_id": "ENST1",
                "transcript_start": 100,
                "transcript_end": 200,
                "rev": False,
                "chrm": "12"
            },
            "ENST2": {
                "transcript_id": "ENST2", 
                "transcript_start": 150,
                "transcript_end": 250,
                "rev": False,
                "chrm": "12"
            }
        }
        
        gene = Gene("TEST", "ENSG123", False, "12", transcripts)
        transcript_ids = [t.transcript_id for t in gene]
        
        assert "ENST1" in transcript_ids
        assert "ENST2" in transcript_ids
        assert len(transcript_ids) == 2
    
    def test_gene_getitem(self):
        """Test accessing transcripts by ID"""
        transcript_data = {
            "transcript_id": "ENST1",
            "transcript_start": 100,
            "transcript_end": 200,
            "rev": False,
            "chrm": "12"
        }
        
        gene = Gene("TEST", "ENSG123", False, "12", {"ENST1": transcript_data})
        
        # Valid transcript
        transcript = gene["ENST1"]
        assert transcript is not None
        assert transcript.transcript_id == "ENST1"
        
        # Invalid transcript
        invalid = gene["NONEXISTENT"]
        assert invalid is None
    
    def test_splice_sites(self):
        """Test splice site aggregation"""
        transcripts = {
            "ENST1": {
                "transcript_id": "ENST1",
                "acceptors": [100, 200],
                "donors": [150, 250],
                "transcript_start": 50,
                "transcript_end": 300,
                "rev": False,
                "chrm": "12"
            },
            "ENST2": {
                "transcript_id": "ENST2",
                "acceptors": [100, 220],  # 100 is shared
                "donors": [180, 250],     # 250 is shared
                "transcript_start": 50,
                "transcript_end": 300,
                "rev": False,
                "chrm": "12"
            }
        }
        
        gene = Gene("TEST", "ENSG123", False, "12", transcripts)
        acceptors, donors = gene.splice_sites()
        
        # Should count shared sites
        assert acceptors[100] == 2  # Shared acceptor
        assert donors[250] == 2     # Shared donor
        assert len(acceptors) == 3  # 100, 200, 220
        assert len(donors) == 3     # 150, 180, 250
    
    def test_primary_transcript_selection(self):
        """Test primary transcript identification"""
        transcripts = {
            "ENST1": {
                "transcript_id": "ENST1",
                "primary_transcript": False,
                "transcript_biotype": "protein_coding",
                "transcript_start": 100,
                "transcript_end": 200,
                "rev": False,
                "chrm": "12"
            },
            "ENST2": {
                "transcript_id": "ENST2",
                "primary_transcript": True, 
                "transcript_biotype": "protein_coding",
                "transcript_start": 150,
                "transcript_end": 250,
                "rev": False,
                "chrm": "12"
            }
        }
        
        gene = Gene("TEST", "ENSG123", False, "12", transcripts)
        primary_id = gene.primary_transcript
        
        assert primary_id == "ENST2"
        
        # Test getting primary transcript object
        primary = gene.transcript()
        assert primary.transcript_id == "ENST2"
    
    def test_primary_transcript_fallback(self):
        """Test fallback to protein-coding when no primary marked"""
        transcripts = {
            "ENST1": {
                "transcript_id": "ENST1",
                "transcript_biotype": "nonsense_mediated_decay",
                "transcript_start": 100,
                "transcript_end": 200,
                "rev": False,
                "chrm": "12"
            },
            "ENST2": {
                "transcript_id": "ENST2",
                "transcript_biotype": "protein_coding",
                "transcript_start": 150,
                "transcript_end": 250,
                "rev": False,
                "chrm": "12"
            }
        }
        
        gene = Gene("TEST", "ENSG123", False, "12", transcripts)
        primary_id = gene.primary_transcript
        
        assert primary_id == "ENST2"  # Should pick protein-coding
    
    @patch('seqmat.sqlite_store.get_organism_config')
    @patch('seqmat.gene.get_organism_config')
    def test_from_file_success_sqlite(self, mock_gene_config, mock_sqlite_config, tmp_path):
        """Test gene loading from genes.db when config has genes_db."""
        gene_data = {
            'gene_name': 'TP53',
            'gene_id': 'ENSG00000141510',
            'rev': False,
            'chrm': '17',
            'transcripts': {}
        }
        db_path = tmp_path / 'genes.db'
        conn = sqlite3.connect(str(db_path))
        conn.execute(
            "CREATE TABLE genes (gene_name TEXT, gene_id TEXT, biotype TEXT, data BLOB)"
        )
        conn.execute(
            "INSERT INTO genes (gene_name, gene_id, biotype, data) VALUES (?, ?, ?, ?)",
            (gene_data['gene_name'], gene_data['gene_id'], 'protein_coding', pickle.dumps(gene_data)),
        )
        conn.commit()
        conn.close()
        config = {'genes_db': str(db_path)}
        mock_gene_config.return_value = config
        mock_sqlite_config.return_value = config
        gene = Gene.from_file('TP53', 'hg38')
        assert gene is not None
        assert gene.gene_name == 'TP53'
        assert gene.gene_id == 'ENSG00000141510'
    
    @patch('seqmat.sqlite_store.get_organism_config')
    @patch('seqmat.gene.get_organism_config')
    def test_from_file_not_configured(self, mock_gene_config, mock_sqlite_config):
        """Test gene loading when organism not configured (patch both gene and sqlite_store paths)."""
        mock_gene_config.side_effect = ValueError("Organism not configured")
        mock_sqlite_config.side_effect = ValueError("Organism not configured")
        
        gene = Gene.from_file('KRAS', 'hg38')
        assert gene is None
    
    @patch('seqmat.sqlite_store.get_organism_config')
    @patch('seqmat.gene.get_organism_config')
    def test_from_file_not_found(self, mock_gene_config, mock_sqlite_config):
        """Test gene loading when organism is configured but has no genes.db."""
        mock_gene_config.return_value = {'MRNA_PATH': '/mock/path'}
        mock_sqlite_config.return_value = {'MRNA_PATH': '/mock/path'}  # no genes_db
        assert Gene.from_file('NONEXISTENT', 'hg38') is None

    @staticmethod
    def _make_db(path, genes):
        conn = sqlite3.connect(path)
        conn.execute("CREATE TABLE genes (gene_name TEXT, gene_id TEXT, biotype TEXT, data BLOB)")
        conn.execute("CREATE INDEX idx_genes_name ON genes(gene_name)")
        conn.execute("CREATE INDEX idx_genes_id ON genes(gene_id)")
        conn.executemany(
            "INSERT INTO genes VALUES (?, ?, ?, ?)",
            [(g["gene_name"], g["gene_id"], "protein_coding", pickle.dumps(g)) for g in genes],
        )
        conn.commit()
        conn.close()

    def test_get_raises_gene_not_found(self, tmp_path):
        """Gene.get raises GeneNotFoundError when genes.db exists but lacks the gene."""
        from seqmat.errors import GeneNotFoundError
        db = tmp_path / "genes.db"
        self._make_db(db, [{"gene_name": "KRAS", "gene_id": "ENSG1", "rev": True, "chrm": "12", "transcripts": {}}])
        cfg = {"genes_db": db}
        with patch("seqmat.gene.get_organism_config", return_value=cfg), \
             patch("seqmat.sqlite_store.get_organism_config", return_value=cfg):
            with pytest.raises(GeneNotFoundError):
                Gene.get("NONEXISTENT", "hg38")
            # symbol lookup is case-insensitive, and Ensembl IDs work too
            assert Gene.get("kras", "hg38").gene_id == "ENSG1"
            assert Gene.get("ENSG1", "hg38").gene_name == "KRAS"

    def test_get_raises_data_unavailable_without_db(self, tmp_path):
        """A configured organism whose genes.db is missing is a setup problem, not a missing gene."""
        from seqmat.errors import DataUnavailableError
        cfg = {"genes_db": tmp_path / "missing.db"}
        with patch("seqmat.gene.get_organism_config", return_value=cfg), \
             patch("seqmat.sqlite_store.get_organism_config", return_value=cfg):
            with pytest.raises(DataUnavailableError):
                Gene.get("KRAS", "hg38")
            assert Gene.from_file("KRAS", "hg38") is None

    def test_primary_transcript_falls_back_to_mane_tag(self):
        """Old genes.db files lost the primary flag but kept the MANE_Select tag."""
        tx = {
            "ENST_A": {"transcript_biotype": "protein_coding", "tag": "basic", "primary_transcript": False},
            "ENST_B": {"transcript_biotype": "protein_coding", "tag": "MANE_Select", "primary_transcript": False},
        }
        assert Gene("G", "ENSG", False, "1", tx).primary_transcript == "ENST_B"
        # an explicit flag still wins
        tx["ENST_A"]["primary_transcript"] = True
        assert Gene("G", "ENSG", False, "1", tx).primary_transcript == "ENST_A"
        # comma-joined tags from the fixed parser
        tx = {
            "ENST_A": {"transcript_biotype": "protein_coding", "tag": "basic"},
            "ENST_B": {"transcript_biotype": "protein_coding", "tag": "basic,Ensembl_canonical"},
        }
        assert Gene("G", "ENSG", False, "1", tx).primary_transcript == "ENST_B"

    @patch('seqmat.sqlite_store.get_organism_config')
    @patch('seqmat.gene.get_organism_config')
    def test_get_raises_organism_not_configured(self, mock_gene_config, mock_sqlite_config):
        """Gene.get raises OrganismNotConfiguredError when the organism has no config."""
        from seqmat.errors import OrganismNotConfiguredError
        mock_gene_config.side_effect = ValueError("not configured")
        mock_sqlite_config.side_effect = ValueError("not configured")

        with pytest.raises(OrganismNotConfiguredError):
            Gene.get('KRAS', 'nope')