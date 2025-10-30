import os
import json
from datetime import datetime
from typing import List, Dict, Optional
from sqlalchemy import create_engine, Column, Integer, String, Float, DateTime, Text, JSON, Index
from sqlalchemy.ext.declarative import declarative_base
from sqlalchemy.orm import sessionmaker
import streamlit as st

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

def get_session():
    """Get a database session"""
    engine = get_engine()
    Session = sessionmaker(bind=engine)
    return Session()

def find_cached_barcode_set(length: int, min_distance: int, min_gc: float, max_gc: float, 
                            max_homopolymer: int, target_count: Optional[int], 
                            generate_all: bool) -> Optional[Dict]:
    """
    Check if a barcode set with these exact parameters exists in the database
    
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
            BarcodeSet.generate_all == generate_all_int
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
            'target_count': r.target_count if r.target_count else 'All',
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
    finally:
        session.close()
