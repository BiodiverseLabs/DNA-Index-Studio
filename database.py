import os
import json
from datetime import datetime
from typing import List, Dict, Optional
from sqlalchemy import create_engine, Column, Integer, String, Float, DateTime, Text, JSON, Index, ForeignKey, or_
from sqlalchemy.ext.declarative import declarative_base
from sqlalchemy.orm import sessionmaker, relationship
import streamlit as st

# Sentinel value for manually uploaded barcode sets (stored in target_count column)
MANUAL_TARGET_SENTINEL = -1

Base = declarative_base()

class BarcodeSet(Base):
    """Model for storing generated barcode sets with their parameters"""
    __tablename__ = 'barcode_sets'
    
    id = Column(Integer, primary_key=True)
    length = Column(Integer, nullable=False)
    min_distance = Column(Integer, nullable=False)
    min_gc = Column(Float, nullable=False)
    max_gc = Column(Float, nullable=False)
    max_homopolymer = Column(Integer, nullable=False)
    target_count = Column(Integer, nullable=True)  # None means "generate all"
    generate_all = Column(Integer, nullable=False, default=1)  # 1=True, 0=False
    
    barcodes = Column(JSON, nullable=False)  # Store as JSON array
    barcode_count = Column(Integer, nullable=False)
    min_pairwise_distance = Column(Integer, nullable=True)
    avg_gc_content = Column(Float, nullable=True)
    
    created_at = Column(DateTime, default=datetime.utcnow)
    
    # Composite index for fast cache lookups
    __table_args__ = (
        Index('idx_barcode_params', 'length', 'min_distance', 'min_gc', 'max_gc', 
              'max_homopolymer', 'generate_all', 'target_count'),
    )
    
    def __repr__(self):
        return f"<BarcodeSet(id={self.id}, length={self.length}, count={self.barcode_count})>"

class Primer(Base):
    """Model for storing primer sequences"""
    __tablename__ = 'primers'
    
    id = Column(Integer, primary_key=True)
    name = Column(String(255), nullable=False)
    primer_type = Column(String(50), nullable=False)  # Forward or Reverse
    sequence = Column(Text, nullable=False)
    length = Column(Integer, nullable=False)
    gc_content = Column(Float, nullable=False)
    region = Column(String(100), nullable=False, default='ITS')
    created_at = Column(DateTime, default=datetime.utcnow)
    
    def __repr__(self):
        return f"<Primer(id={self.id}, name={self.name}, type={self.primer_type}, region={self.region})>"

class PrimerPool(Base):
    """Model for storing primer pools"""
    __tablename__ = 'primer_pools'
    
    id = Column(Integer, primary_key=True)
    name = Column(String(255), nullable=False, unique=True)
    description = Column(Text, nullable=True)
    created_at = Column(DateTime, default=datetime.utcnow)
    
    # Relationship to pool members
    members = relationship("PrimerPoolMember", back_populates="pool", cascade="all, delete-orphan")
    
    def __repr__(self):
        return f"<PrimerPool(id={self.id}, name={self.name})>"

class PrimerPoolMember(Base):
    """Model for storing the many-to-many relationship between pools and primers"""
    __tablename__ = 'primer_pool_members'
    
    id = Column(Integer, primary_key=True)
    pool_id = Column(Integer, ForeignKey('primer_pools.id'), nullable=False)
    primer_id = Column(Integer, ForeignKey('primers.id', ondelete='CASCADE'), nullable=False)
    added_at = Column(DateTime, default=datetime.utcnow)
    
    # Relationships
    pool = relationship("PrimerPool", back_populates="members")
    
    def __repr__(self):
        return f"<PrimerPoolMember(pool_id={self.pool_id}, primer_id={self.primer_id})>"

@st.cache_resource
def get_engine():
    """Create and cache database engine"""
    database_url = os.environ.get('DATABASE_URL')
    if not database_url:
        raise ValueError("DATABASE_URL environment variable not set")
    
    # Add connection pooling and SSL parameters
    return create_engine(
        database_url,
        pool_pre_ping=True,  # Verify connections before using them
        pool_recycle=3600,   # Recycle connections after 1 hour
        connect_args={
            'connect_timeout': 10,
            'options': '-c statement_timeout=30000'  # 30 second timeout
        }
    )

def init_db():
    """Initialize database tables"""
    try:
        engine = get_engine()
        Base.metadata.create_all(engine)
    except Exception as e:
        # Log error but don't crash the app
        print(f"Database initialization error: {e}")
        # Re-raise to let caller handle it
        raise

@st.cache_resource
def get_session_factory():
    """Create and cache the session factory"""
    engine = get_engine()
    return sessionmaker(bind=engine)


def get_session():
    """Get a database session"""
    Session = get_session_factory()
    return Session()

def find_cached_barcode_set(length: int, min_distance: int, min_gc: float, max_gc: float, 
                            max_homopolymer: int, target_count: Optional[int], 
                            generate_all: bool) -> Optional[Dict]:
    """
    Check if a barcode set with these exact parameters exists in the database
    
    Note: Excludes manually uploaded sets (target_count == MANUAL_TARGET_SENTINEL) from cache lookups
    
    Returns:
        Dictionary with barcode data if found, None otherwise
    """
    session = get_session()
    try:
        # Convert generate_all bool to int for database query
        generate_all_int = 1 if generate_all else 0
        
        query = session.query(BarcodeSet).filter(
            BarcodeSet.length == length,
            BarcodeSet.min_distance == min_distance,
            BarcodeSet.min_gc == min_gc,
            BarcodeSet.max_gc == max_gc,
            BarcodeSet.max_homopolymer == max_homopolymer,
            BarcodeSet.generate_all == generate_all_int,
            # Exclude manual imports but keep NULL (generate all) and numeric target counts
            or_(BarcodeSet.target_count.is_(None), BarcodeSet.target_count != MANUAL_TARGET_SENTINEL)
        )
        
        # If not generating all, also match target_count
        if not generate_all and target_count is not None:
            query = query.filter(BarcodeSet.target_count == target_count)
        
        result = query.first()
        
        if result:
            return {
                'id': result.id,
                'barcodes': result.barcodes,
                'barcode_count': result.barcode_count,
                'min_pairwise_distance': result.min_pairwise_distance,
                'avg_gc_content': result.avg_gc_content,
                'created_at': result.created_at,
                'parameters': {
                    'length': result.length,
                    'min_distance': result.min_distance,
                    'min_gc': result.min_gc,
                    'max_gc': result.max_gc,
                    'max_homopolymer': result.max_homopolymer,
                    'target_count': result.target_count,
                    'generate_all': bool(result.generate_all)
                }
            }
        return None
    finally:
        session.close()

def save_barcode_set(length: int, min_distance: int, min_gc: float, max_gc: float,
                     max_homopolymer: int, target_count: Optional[int], generate_all: bool,
                     barcodes: List[str], min_pairwise_distance: int, 
                     avg_gc_content: float) -> int:
    """
    Save a generated barcode set to the database
    
    Returns:
        The ID of the saved barcode set
    """
    session = get_session()
    try:
        # Convert generate_all bool to int for database storage
        generate_all_int = 1 if generate_all else 0
        
        barcode_set = BarcodeSet(
            length=length,
            min_distance=min_distance,
            min_gc=min_gc,
            max_gc=max_gc,
            max_homopolymer=max_homopolymer,
            target_count=target_count,
            generate_all=generate_all_int,
            barcodes=barcodes,
            barcode_count=len(barcodes),
            min_pairwise_distance=min_pairwise_distance,
            avg_gc_content=avg_gc_content
        )
        
        session.add(barcode_set)
        session.commit()
        
        return barcode_set.id
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

def get_all_barcode_sets() -> List[Dict]:
    """
    Get all saved barcode sets
    
    Returns:
        List of dictionaries containing barcode set information
    """
    session = get_session()
    try:
        results = session.query(BarcodeSet).order_by(BarcodeSet.created_at.desc()).all()
        
        return [{
            'id': r.id,
            'length': r.length,
            'barcode_count': r.barcode_count,
            'min_distance': r.min_distance,
            'gc_range': f"{r.min_gc:.2f}-{r.max_gc:.2f}",
            'max_homopolymer': r.max_homopolymer,
            'target_count': 'Manual' if r.target_count == MANUAL_TARGET_SENTINEL else ('All' if r.target_count is None else r.target_count),
            'created_at': r.created_at.strftime('%Y-%m-%d %H:%M'),
            'avg_gc': f"{r.avg_gc_content:.3f}" if r.avg_gc_content else 'N/A'
        } for r in results]
    finally:
        session.close()

def load_barcode_set_by_id(set_id: int) -> Optional[Dict]:
    """
    Load a specific barcode set by ID
    
    Returns:
        Dictionary with full barcode data if found, None otherwise
    """
    session = get_session()
    try:
        result = session.query(BarcodeSet).filter(BarcodeSet.id == set_id).first()
        
        if result:
            return {
                'id': result.id,
                'barcodes': result.barcodes,
                'barcode_count': result.barcode_count,
                'min_pairwise_distance': result.min_pairwise_distance,
                'avg_gc_content': result.avg_gc_content,
                'created_at': result.created_at,
                'parameters': {
                    'length': result.length,
                    'min_distance': result.min_distance,
                    'min_gc': result.min_gc,
                    'max_gc': result.max_gc,
                    'max_homopolymer': result.max_homopolymer,
                    'target_count': result.target_count,
                    'generate_all': bool(result.generate_all)
                }
            }
        return None
    finally:
        session.close()

def delete_barcode_set(set_id: int) -> bool:
    """
    Delete a barcode set by ID
    
    Returns:
        True if deleted, False if not found
    """
    session = get_session()
    try:
        result = session.query(BarcodeSet).filter(BarcodeSet.id == set_id).first()
        if result:
            session.delete(result)
            session.commit()
            return True
        return False
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

# Primer management functions

def save_primer(name: str, primer_type: str, sequence: str, length: int, gc_content: float, region: str = 'ITS') -> int:
    """
    Save a primer to the database
    
    Returns:
        The ID of the saved primer
    """
    session = get_session()
    try:
        primer = Primer(
            name=name,
            primer_type=primer_type,
            sequence=sequence,
            length=length,
            gc_content=gc_content,
            region=region
        )
        
        session.add(primer)
        session.commit()
        
        return primer.id
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

def get_all_primers() -> List[Dict]:
    """
    Get all saved primers
    
    Returns:
        List of dictionaries containing primer information
    """
    session = get_session()
    try:
        results = session.query(Primer).order_by(Primer.created_at.desc()).all()
        
        return [{
            'id': r.id,
            'Name': r.name,
            'Type': r.primer_type,
            'Region': r.region,
            'Sequence': r.sequence,
            'Length': r.length,
            'GC Content': f"{r.gc_content:.3f}"
        } for r in results]
    finally:
        session.close()

def delete_primer(primer_id: int) -> bool:
    """
    Delete a primer by ID
    
    Returns:
        True if deleted, False if not found
    """
    session = get_session()
    try:
        result = session.query(Primer).filter(Primer.id == primer_id).first()
        if result:
            session.delete(result)
            session.commit()
            return True
        return False
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

def delete_all_primers() -> int:
    """
    Delete all primers
    
    Returns:
        Number of primers deleted
    """
    session = get_session()
    try:
        count = session.query(Primer).delete()
        session.commit()
        return count
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

# Primer pool management functions

def create_primer_pool(name: str, description: str = "") -> int:
    """
    Create a new primer pool
    
    Returns:
        The ID of the created pool
    """
    session = get_session()
    try:
        pool = PrimerPool(
            name=name,
            description=description
        )
        
        session.add(pool)
        session.commit()
        
        return pool.id
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

def get_all_primer_pools() -> List[Dict]:
    """
    Get all primer pools with their primer counts
    
    Returns:
        List of dictionaries containing pool information
    """
    session = get_session()
    try:
        results = session.query(PrimerPool).order_by(PrimerPool.created_at.desc()).all()
        
        pools = []
        for pool in results:
            primer_count = session.query(PrimerPoolMember).filter(
                PrimerPoolMember.pool_id == pool.id
            ).count()
            
            pools.append({
                'id': pool.id,
                'name': pool.name,
                'description': pool.description or '',
                'primer_count': primer_count,
                'created_at': pool.created_at.strftime('%Y-%m-%d %H:%M')
            })
        
        return pools
    finally:
        session.close()

def get_pool_primers(pool_id: int) -> List[Dict]:
    """
    Get all primers in a specific pool
    
    Returns:
        List of primer dictionaries
    """
    session = get_session()
    try:
        # Join PrimerPoolMember with Primer to get full primer details
        results = session.query(Primer).join(
            PrimerPoolMember, Primer.id == PrimerPoolMember.primer_id
        ).filter(
            PrimerPoolMember.pool_id == pool_id
        ).all()
        
        return [{
            'id': r.id,
            'Name': r.name,
            'Type': r.primer_type,
            'Region': r.region,
            'Sequence': r.sequence,
            'Length': r.length,
            'GC Content': f"{r.gc_content:.3f}"
        } for r in results]
    finally:
        session.close()

def add_primer_to_pool(pool_id: int, primer_id: int) -> bool:
    """
    Add a primer to a pool
    
    Returns:
        True if added, False if already exists
    """
    session = get_session()
    try:
        # Check if already exists
        existing = session.query(PrimerPoolMember).filter(
            PrimerPoolMember.pool_id == pool_id,
            PrimerPoolMember.primer_id == primer_id
        ).first()
        
        if existing:
            return False
        
        member = PrimerPoolMember(
            pool_id=pool_id,
            primer_id=primer_id
        )
        
        session.add(member)
        session.commit()
        return True
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

def remove_primer_from_pool(pool_id: int, primer_id: int) -> bool:
    """
    Remove a primer from a pool
    
    Returns:
        True if removed, False if not found
    """
    session = get_session()
    try:
        result = session.query(PrimerPoolMember).filter(
            PrimerPoolMember.pool_id == pool_id,
            PrimerPoolMember.primer_id == primer_id
        ).first()
        
        if result:
            session.delete(result)
            session.commit()
            return True
        return False
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

def delete_primer_pool(pool_id: int) -> bool:
    """
    Delete a primer pool and all its members
    
    Returns:
        True if deleted, False if not found
    """
    session = get_session()
    try:
        result = session.query(PrimerPool).filter(PrimerPool.id == pool_id).first()
        if result:
            session.delete(result)
            session.commit()
            return True
        return False
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()
